"""suncat.export and tools/export_dataset.py: flags, the netCDF layout and the CSV, on planted gridded tables."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.io import netcdf_file

from suncat import export as ex

REPO = Path(__file__).resolve().parents[1]


def _cast(cast, n=10, start=2.0, **over):
    p = start + np.arange(n, dtype=float)
    d = {"cruise_id": "ZZ_01", "cast_id": cast, "pressure_db": p, "ctd_pressure_db": p, "depSM": p * 0.99,
         "tv290C": 28 - p * 0.1, "sal00": 35 + p * 0.001, "sigma-theta00": 22 + p * 0.01, "sbox0Mm/Kg": 200 - p,
         "nitrate_uM": np.linspace(0, 10, n), "nitrate_n": 2, "nitrate_sd": 0.1, "nitrate_updown_uM": 0.5,
         "nitrate_hyst_flag": False, "nitrate_lag_limited": True, "nitrate_slow_response": False,
         "suna_tau_s": 6.0, "suna_time_offset_s": -5.0, "chl_mg_m3": 0.5, "chl_n": 4, "chl_above_cal": False,
         "chl_npq_risk": False, "chl_npq_risk_par": ""}
    d.update(over)
    return pd.DataFrame(d)


@pytest.fixture
def cruise(tmp_path):
    root = tmp_path / "root"
    c = root / "cruises" / "ZZ_01"
    g = c / "L3" / "gridded"
    g.mkdir(parents=True)
    (root / "metadata").mkdir()
    a = _cast("ZZ_01_CTD_01")
    a.loc[0:1, "chl_npq_risk"] = True                          # top bins in daylight
    a.loc[5, "nitrate_hyst_flag"] = True                       # legs disagree
    a.loc[6, "nitrate_uM"] = np.nan                            # no SUNA frame
    a.to_csv(g / "ZZ_01_CTD_01_L3_1m_down.csv", index=False)
    b = _cast("ZZ_01_CTD_02", n=6, start=4.0, nitrate_slow_response=True)
    b["bad_bin_reason"] = ""
    b.loc[5, ["tv290C", "sal00", "nitrate_uM", "chl_mg_m3"]] = np.nan
    b.loc[5, "bad_bin_reason"] = "bottom contact"
    b.to_csv(g / "ZZ_01_CTD_02_L3_1m_down.csv", index=False)
    meta = c / "metadata"
    meta.mkdir()
    pd.DataFrame({"cast_id": ["ZZ_01_CTD_01", "ZZ_01_CTD_02"], "station": ["A1", "A2"],
                  "date_time_utc_start": ["2026-04-20 10:00:00", "2026-04-20 13:00:00"],
                  "lat_deg": [5.4, 5.3], "lon_deg": [-0.15, ""]}).to_csv(meta / "stations.csv", index=False)
    (meta / "suna_calibration.json").write_text(json.dumps({"mode": "fit"}))
    return root, c


def _build(c, cal):
    from suncat.casts import read_cast_positions
    pos = read_cast_positions(c / "metadata", "ZZ_01", ["ZZ_01_CTD_01", "ZZ_01_CTD_02"])
    return ex.build("ZZ_01", c / "L3" / "gridded", pos, ex.stations_from(c / "metadata"), cal)


def test_flags_follow_the_rules(cruise):
    _, c = cruise
    t = _build(c, {"mode": "fit"}).table.set_index(["cast_id", "PRES"])
    a, b = "ZZ_01_CTD_01", "ZZ_01_CTD_02"
    assert (t["TEMP_QC"].loc[a] == 1).all() and (t["DOXY_QC"] == 2).all()
    assert t.loc[(a, 2.0), "CPHL_QC"] == 3 and t.loc[(a, 4.0), "CPHL_QC"] == 1      # quenching risk
    assert t.loc[(a, 7.0), "NTRA_QC"] == 3 and t.loc[(a, 8.0), "NTRA_QC"] == 9      # down/up, missing
    assert t.loc[(a, 9.0), "NTRA_QC"] == 1
    assert (t["NTRA_QC"].loc[b].iloc[:-1] == 3).all()                               # slow cast
    last = t.loc[(b, 9.0)]                                                          # blanked bin
    assert last["TEMP_QC"] == 4 and last["NTRA_QC"] == 4 and last["BAD_BIN_REASON"] == "bottom contact"
    assert last["SIGMA_THETA_QC"] == 1                                              # not blanked


def test_provisional_nitrate_calibration_is_not_evaluated(cruise):
    _, c = cruise
    t = _build(c, {"mode": "adopted", "a1": 1, "a0": 0, "source": "PROVISIONAL: onboard"}).table
    ok = t["NTRA"].notna()
    assert set(t.loc[ok, "NTRA_QC"]) <= {2, 3} and (t.loc[ok, "NTRA_QC"] == 2).any()
    assert ex.nitrate_calibration_state({"mode": "adopted", "a1": 0.88, "a0": -0.5, "source": "fit"}) == 1
    assert ex.nitrate_calibration_state(None) == 2


def test_netcdf_layout_and_attributes(cruise, tmp_path):
    _, c = cruise
    exp = _build(c, {"mode": "fit"})
    path = ex.write_netcdf(exp, tmp_path / "x.nc", {"title": "test", "summary": ""}, "made by a test")
    f = netcdf_file(str(path), mmap=False)
    try:
        assert f.dimensions["profile"] == 2 and f.dimensions["PRES"] == 10         # 2 to 11 dbar
        assert f.Conventions == b"CF-1.8, ACDD-1.3" and f.featureType == b"profile" and f.title == b"test"
        assert not hasattr(f, "summary")                                           # empty attributes left out
        pres = f.variables["PRES"][:]
        temp = f.variables["TEMP"][:]
        q = f.variables["TEMP_QC"][:]
        assert pres[0] == 2.0 and temp[0, 0] == pytest.approx(27.8)
        assert temp[1, 0] == ex.FILL and q[1, 0] == 9                              # cast 2 starts at 4 dbar
        assert q[1, 7] == 4                                                        # its blanked 9 dbar bin
        assert f.variables["profile_id"][0].tobytes().decode().strip() == "ZZ_01_CTD_01"
        assert f.variables["LONGITUDE"][1] == ex.FILL                              # no position
        assert list(f.variables["NTRA_QC"].flag_values) == [1, 2, 3, 4, 9]
        assert f.variables["NTRA"].units == b"mmol m-3"
    finally:
        f.close()
    assert any("without a position" in n for n in exp.notes)


def test_the_tool_writes_three_files(cruise):
    root, c = cruise
    r = subprocess.run([sys.executable, str(REPO / "tools" / "export_dataset.py"), "ZZ_01"], capture_output=True,
                       text=True, timeout=120, env=dict(os.environ, CTD_PIPELINE_ROOT=str(root), CTD_PIPELINE_LAYOUT="v2"))
    assert r.returncode == 0, r.stdout + r.stderr
    out = c / "L3" / "export"
    csv = pd.read_csv(out / "ZZ_01_profiles.csv")
    assert len(csv) == 16 and {"TEMP_QC", "NTRA_QC", "BAD_BIN_REASON", "time_utc"} <= set(csv.columns)
    assert csv["time_utc"].iloc[0] == "2026-04-20T10:00:00Z"
    var = pd.read_csv(out / "ZZ_01_variables.csv")
    assert "mass_concentration_of_chlorophyll_a_in_sea_water" in set(var["standard_name"])
    assert (out / "ZZ_01_profiles.nc").is_file()
    assert "dataset attributes still to fill" in r.stdout
