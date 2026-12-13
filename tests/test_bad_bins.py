"""metadata/ctd_bad_bins.csv: bins blanked for a known instrument problem (P45_08 cast 09 touched the seafloor,
Dec 2026). Unit tests of suncat.qc.bad_bins, then step08 and step04 on a copy of cruises/_EXAMPLE: the named bins
are blank with the reason beside them, every other bin and every other cast is byte-identical to a run without the
file. Nothing is written into the repo. The notebook part is skipped where nbclient and ipykernel are missing."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from suncat.qc.bad_bins import mask_bad_bins, read_bad_bins  # noqa: E402

HEADER = "cast_id,from_dbar,to_dbar,variables,reason\n"


def _rules(tmp_path, body):
    (tmp_path / "ctd_bad_bins.csv").write_text(HEADER + body, encoding="utf-8")
    return read_bad_bins(tmp_path)


def _cast():
    return pd.DataFrame({"prdM": [68.9, 70.0, 71.0, 71.7], "depSM": [68.6, 69.6, 70.6, 71.3],
                         "t090C": [18.23, 18.12, 18.10, 18.10], "sal00": [35.79, 35.80, 35.75, 33.99],
                         "sigma-t00": [25.83, 25.86, 25.82, 24.47], "nbin": [24, 24, 24, 10],
                         "flag": [0.0, 0.0, 0.0, 0.0]})


def test_no_file_means_no_rules_and_no_change(tmp_path):
    rules = read_bad_bins(tmp_path)
    assert rules.empty
    df = _cast()
    out, n = mask_bad_bins(df, "C09", rules)
    assert n == 0 and out is df and "bad_bin_reason" not in out


def test_all_blanks_measured_columns_and_keeps_where_the_bin_is(tmp_path):
    rules = _rules(tmp_path, 'C09,70.5,80,all,"bottom contact"\n')
    out, n = mask_bad_bins(_cast(), "C09", rules)
    assert n == 2
    assert out.loc[2:, ["t090C", "sal00", "sigma-t00"]].isna().all().all()
    assert out.loc[:1, "sal00"].tolist() == [35.79, 35.80]
    assert out["prdM"].tolist() == _cast()["prdM"].tolist() and out["depSM"].notna().all()
    assert out["nbin"].notna().all() and out["flag"].notna().all()
    assert out["bad_bin_reason"].tolist() == ["", "", "bottom contact", "bottom contact"]


def test_patterns_blank_only_the_named_variables(tmp_path):
    rules = _rules(tmp_path, 'C09,71.5,80,sal;sigma,"conductivity cell"\n')
    out, n = mask_bad_bins(_cast(), "C09", rules)
    assert n == 1 and np.isnan(out.loc[3, "sal00"]) and np.isnan(out.loc[3, "sigma-t00"])
    assert out.loc[3, "t090C"] == 18.10


def test_other_casts_are_untouched(tmp_path):
    rules = _rules(tmp_path, 'C09,0,999,all,"x"\n')
    df = _cast()
    out, n = mask_bad_bins(df, "C08", rules)
    assert n == 0 and out is df


def test_two_rules_on_one_bin_keep_both_reasons(tmp_path):
    rules = _rules(tmp_path, 'C09,71,80,sal,"a"\nC09,71.5,80,t09,"b"\n')
    out, _ = mask_bad_bins(_cast(), "C09", rules)
    assert out.loc[3, "bad_bin_reason"] == "a; b" and out.loc[2, "bad_bin_reason"] == "a"


def test_counts_and_flags_keep_their_type_outside_the_rule(tmp_path):
    df = pd.DataFrame({"pressure_db": [1.0, 2.0, 3.0], "nitrate_n": [5, 6, 7], "hyst": [True, False, True]})
    rules = _rules(tmp_path, 'C,3,3,all,"x"\n')
    out, _ = mask_bad_bins(df, "C", rules)
    assert out["nitrate_n"].tolist()[:2] == [5, 6] and str(out["nitrate_n"].dtype) == "Int64"
    assert out["hyst"].tolist()[:2] == [True, False] and pd.isna(out.loc[2, "hyst"])


@pytest.mark.parametrize("body", ['C,80,70,all,"from above to"\n', 'C,deep,80,all,"not a number"\n'])
def test_bad_ranges_are_refused(tmp_path, body):
    with pytest.raises(ValueError):
        _rules(tmp_path, body)


def _run(nb: str, env: dict) -> str:
    r = subprocess.run([sys.executable, str(REPO / "tools" / "run_notebook.py"),
                        str(REPO / "processing_scripts" / "notebook" / f"{nb}.ipynb"),
                        "--set", "CRUISE_ID=_EXAMPLE", "--timeout", "300"],
                       env=env, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, f"{nb} failed:\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}"
    return r.stdout


def _products(cruise: Path) -> dict:
    files = list((cruise / "L3" / "gridded").glob("*.csv")) + list((cruise / "L3" / "CTD" / "profiles_readable").glob("*.csv"))
    return {f.name: f.read_text(encoding="utf-8-sig") for f in files}


def test_steps_08_and_04_blank_the_rule_and_nothing_else(tmp_path):
    pytest.importorskip("nbclient")
    pytest.importorskip("ipykernel")
    shutil.copytree(REPO / "cruises" / "_EXAMPLE", tmp_path / "cruises" / "_EXAMPLE")
    shutil.copytree(REPO / "metadata" / "calibration", tmp_path / "metadata" / "calibration")
    cruise = tmp_path / "cruises" / "_EXAMPLE"
    env = dict(os.environ, CTD_PIPELINE_ROOT=str(tmp_path), MPLBACKEND="Agg", SUNCAT_HEADLESS="1")
    for nb in ("step08_grid_l3", "step04_plot_profiles"):
        _run(nb, env)
    before = _products(cruise)
    (cruise / "metadata" / "ctd_bad_bins.csv").write_text(HEADER + '_EXAMPLE_CTD_02,44,99,all,"bottom contact (test)"\n',
                                                          encoding="utf-8")
    out = _run("step08_grid_l3", env) + _run("step04_plot_profiles", env)
    assert "_EXAMPLE_CTD_02: 2 bin(s) blanked" in out
    after = _products(cruise)
    assert set(before) == set(after)
    for name in before:
        if "CTD_02" not in name:
            assert after[name] == before[name], f"{name} changed without a rule"
    g = pd.read_csv(cruise / "L3" / "gridded" / "_EXAMPLE_CTD_02_L3_1m_down.csv")
    deep = g["pressure_db"] >= 44
    assert g.loc[deep, ["sal00", "tv290C"]].isna().all().all()
    assert (g.loc[deep, "bad_bin_reason"] == "bottom contact (test)").all() and g.loc[~deep, "bad_bin_reason"].isna().all()
    old = before["_EXAMPLE_CTD_02_L3_1m_down.csv"].splitlines()
    new = after["_EXAMPLE_CTD_02_L3_1m_down.csv"].splitlines()
    shallow = [i for i, ln in enumerate(old[1:], 1) if float(ln.split(",")[2]) < 44]
    assert all(new[i].rsplit(",", 1)[0] == old[i] for i in shallow)
    r = pd.read_csv(cruise / "L3" / "CTD" / "profiles_readable" / "_EXAMPLE_CTD_02_readable.csv")
    assert r.loc[r["Pressure_db"] >= 44, "Salinity_PSU"].isna().all() and "Bad_bin_reason" in r
