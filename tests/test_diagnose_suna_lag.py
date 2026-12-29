"""tools/diagnose_suna_lag.py: tell a time-constant response from a flushing (per metre travelled) response by
how each scales across casts profiled at different speeds, and read the clock from step04's water entry."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


GEN = _load("make_synthetic_cruise", "tools/make_synthetic_cruise.py")
DSL = _load("diagnose_suna_lag", "tools/diagnose_suna_lag.py")
CRUISE = "ZZ12_03"
STRETCH = (0.8, 1.25, 2.0, 3.0)        # cast k's clock runs this much slower: speeds from about 1.1 to 0.3 m/s


def _response(t, z, kind, par, delay, f, sub=20):
    """The sensor's reading: water from z(t - delay), seen through a first-order response per second (kind
    "time", par = tau s) or per metre travelled (kind "distance", par = L m), integrated 20 times finer."""
    tf = np.concatenate([np.linspace(t[i], t[i + 1], sub, endpoint=False) for i in range(len(t) - 1)] + [t[-1:]])
    zf = np.interp(tf - delay, t, z)
    x = f(zf)
    sf = np.concatenate([[0.0], np.cumsum(np.abs(np.diff(zf)))])
    y = np.empty_like(x)
    y[0] = x[0]
    for i in range(1, len(x)):
        step = tf[i] - tf[i - 1] if kind == "time" else sf[i] - sf[i - 1]
        y[i] = y[i - 1] + (x[i] - y[i - 1]) * (1 - np.exp(-step / par))
    return np.interp(t, tf, y)


def _cruise(root, kind, par, delay=16.0, noise=0.2):
    C = GEN.make_cruise(root, CRUISE)
    rng = np.random.default_rng(2)
    for k, f in enumerate(sorted((C / "L2/nitrate").glob("*_nitrate_QC.csv"))):
        d = pd.read_csv(f)
        tt = pd.to_datetime(d["utc_time"], format="ISO8601")
        t = (tt - tt.iloc[0]).dt.total_seconds().to_numpy(float) * STRETCH[k]   # same path, slower or faster
        d["utc_time"] = (tt.iloc[0] + pd.to_timedelta(t, unit="s")).astype(str)
        d["no3_qc"] = _response(t, d["depth_m"].to_numpy(float), kind, par, delay, GEN.no3_true) \
            + rng.normal(0, noise, len(d))
        d["L1_clean"] = True
        d.to_csv(f, index=False)
    return C


@pytest.mark.parametrize("kind, par", [("time", 8.0), ("distance", 4.0)])
def test_the_speed_dependence_tells_time_from_flushing(tmp_path, monkeypatch, kind, par):
    _cruise(tmp_path, kind, par)
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    r = DSL.response(CRUISE, 16.0, say=lambda *a, **k: None)
    T = r["table"]
    assert r["mode"] == kind, (r["verdict"], r["slope"])
    if kind == "time":
        assert np.allclose(T["tau_s"], par, atol=1.5), T["tau_s"].tolist()
        assert abs(r["slope"]["b"]) < 0.3
    else:
        assert np.allclose(T["L_m"], par, atol=0.75), T["L_m"].tolist()
        assert abs(r["slope"]["b"] + 1) < 0.3


def test_clock_uses_water_entry_and_reports_exit(tmp_path, monkeypatch):
    C = GEN.make_cruise(tmp_path, CRUISE)
    tl = C / "_audit" / "suna" / "time_lag"
    tl.mkdir(parents=True)
    n = 12
    pd.DataFrame({"cast": [f"{CRUISE}_CTD_{i:03d}" for i in range(n)],
                  "entry_offset_s": 16 + np.random.default_rng(0).normal(0, 1, n),
                  "exit_offset_s": 22 + np.random.default_rng(1).normal(0, 4, n)}       # wet path lingers at exit
                 ).to_csv(tl / f"{CRUISE}__suna_clock_events.csv", index=False)
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    ck = DSL.clock(CRUISE, say=lambda *a, **k: None)
    assert abs(ck["entry_median"] - 16) < 1 and ck["entry_ci"][0] < 16 < ck["entry_ci"][1]
    assert ck["exit_minus_entry"] > 3 and ck["p_sign"] < 0.05


def test_conditions_test_names_the_property_that_goes_with_tau():
    rng = np.random.default_rng(1)          # a seed whose random speeds are not correlated with tau by chance
    n = 20
    t_range = rng.uniform(1, 15, n)
    T = pd.DataFrame({"tau_s": 3 + 2.5 * t_range + rng.normal(0, 1, n), "tau_edge": False,
                      "speed": rng.uniform(0.4, 0.7, n), "max_depth": rng.uniform(30, 300, n), "t_range": t_range,
                      "t_min": 25 - t_range, "duration": rng.uniform(100, 1200, n)})
    c = DSL.conditions_test(T, say=lambda *a, **k: None)
    assert c["t_range"]["rho"] > 0.8 and c["t_range"]["p"] < 0.01
    assert c["t_min"]["rho"] < -0.8
    assert abs(c["speed"]["rho"]) < 0.5


def test_a_clock_already_applied_is_not_counted_twice(tmp_path, monkeypatch):
    # frames written by step03 after a -16 s clock correction carry suna_time_offset_s; step04's events still
    # report the raw +16 s, so the delay the diagnosis applies must be the remainder, 0
    C = _cruise(tmp_path, "time", 8.0, delay=0.0)
    for f in sorted((C / "L2/nitrate").glob("*_nitrate_QC.csv")):
        d = pd.read_csv(f)
        d["suna_time_offset_s"] = -16.0
        d.to_csv(f, index=False)
    tl = C / "_audit" / "suna" / "time_lag"
    tl.mkdir(parents=True)
    pd.DataFrame({"cast": [f"{CRUISE}_CTD_{i:03d}" for i in range(1, 5)], "entry_offset_s": [15.9, 16.1, 16.2, 16.0],
                  "exit_offset_s": [16.5, 15.5, 16.3, 16.1]}).to_csv(tl / f"{CRUISE}__suna_clock_events.csv", index=False)
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    out = DSL.diagnose(CRUISE, bottles=False, say=lambda *a, **k: None)
    assert out["delay"] == 0.0
    assert np.allclose(out["response"]["table"]["tau_s"], 8.0, atol=1.5)


def test_an_entry_delay_from_too_few_casts_is_refused(tmp_path, monkeypatch):
    # P45_06 before the file move: one cast gave -201 s and the diagnosis fitted everything to it
    C = _cruise(tmp_path, "time", 8.0, delay=0.0)
    tl = C / "_audit" / "suna" / "time_lag"
    tl.mkdir(parents=True)
    pd.DataFrame({"cast": [f"{CRUISE}_CTD_{i:03d}" for i in range(1, 5)], "entry_offset_s": [-201.3, np.nan, np.nan, np.nan],
                  "exit_offset_s": [np.nan, 28.1, np.nan, np.nan]}).to_csv(tl / f"{CRUISE}__suna_clock_events.csv", index=False)
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    with pytest.raises(SystemExit, match="rests on 1 cast"):
        DSL.diagnose(CRUISE, bottles=False, say=lambda *a, **k: None)


def _start_cast(tau, amp, T0=60.0, seed=0, zmax=120.0, v=0.5, noise=0.2):
    """One cast at v m/s down and up (20 s stop at the bottom), a tanh nitracline at 30 m seen through a tau s
    response, plus a transient amp * exp(-t / T0) from immersion (water or air left in the path)."""
    nd = int(zmax / v)
    z = np.concatenate([np.linspace(1, zmax, nd), np.full(20, zmax), np.linspace(zmax, 1, nd)])
    t = np.arange(len(z), dtype=float)
    y = _response(t, z, "time", tau, 0.0, lambda q: 5 + 8 * (1 + np.tanh((q - 30) / 6)))
    y = y + amp * np.exp(-t / T0) + np.random.default_rng(seed).normal(0, noise, len(t))
    down = np.arange(len(t)) < nd
    return pd.DataFrame({"t": pd.Timestamp("2026-08-01", tz="UTC") + pd.to_timedelta(t, unit="s"), "z": z, "v": y,
                         "down": down, "up": ~down})


def test_a_start_transient_is_told_from_a_slow_sensor():
    taus = np.arange(0, 90.5, 1.0)
    # a 6 s sensor with a -6 umol/L transient over 60 s: the lag alone reads it as a longer tau; with the
    # transient allowed, tau is the sensor's 6 s and the amplitude is recovered
    r = DSL.start_of_cast(_start_cast(6.0, -6.0), taus)
    assert r["tau_lag"] > 9.0 and abs(r["tau_tr"] - 6.0) <= 0.5 and abs(r["tr_amp"] + 6.0) <= 0.5, r
    assert r["rms_tr"] < 0.5 * r["rms_lag"]
    # a truly slow (25 s) sensor with no transient keeps its tau, and the transient comes out near zero
    r = DSL.start_of_cast(_start_cast(25.0, 0.0), taus)
    assert abs(r["tau_tr"] - 25.0) <= 1.0 and abs(r["tr_amp"]) < 0.5, r


def test_idle_times_and_first_cast_of_the_day():
    t0 = pd.Timestamp("2026-08-01 10:00", tz="UTC")
    mk = lambda start, mins: pd.DataFrame({"t": start + pd.to_timedelta(np.arange(0, mins * 60, 60), unit="s")})
    I = DSL.idle_times({"a": mk(t0, 10), "b": mk(t0 + pd.Timedelta(hours=1), 10),
                        "c": mk(t0 + pd.Timedelta(hours=25), 10)}).set_index("cast")
    assert np.isnan(I.loc["a", "idle_h"]) and I.loc["a", "first_of_day"]
    assert abs(I.loc["b", "idle_h"] - (1 - 9 / 60)) < 1e-9 and not I.loc["b", "first_of_day"]
    assert abs(I.loc["c", "idle_h"] - (24 - 9 / 60)) < 1e-9 and I.loc["c", "first_of_day"]


def test_cast_conditions_leave_out_time_at_the_surface(tmp_path, monkeypatch):
    """step03 labels every frame after the bottom "up", to the end of the record, so the up leg can end with
    minutes at the surface (P45_06 after the 11 Dec 2026 rebuild: 24 to 141 s). Duration and temperatures are
    measured on leg frames deeper than SURFACE_DBAR, so that tail does not count."""
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    d = DSL.pp.product_dir(CRUISE, "nitrate_qc")
    d.mkdir(parents=True)
    t0 = pd.Timestamp("2026-04-16T16:27:19Z")
    z = np.r_[np.linspace(2.6, 80, 100), np.linspace(80, 1.5, 100), np.full(120, -0.1)]     # 120 s at the surface
    temp = np.r_[np.linspace(28, 18, 100), np.linspace(18, 28, 100), np.full(120, 31.0)]   # warm air at the end
    pd.DataFrame({"utc_time": [(t0 + pd.Timedelta(seconds=i)).isoformat() for i in range(len(z))],
                  "leg": ["down"] * 100 + ["up"] * 220, "pressure_db": z, "temp_c": temp}
                 ).to_csv(d / f"{CRUISE}_CTD_01_nitrate_QC.csv", index=False)
    row = DSL.cast_conditions(CRUISE).iloc[0]
    assert row["duration"] == pytest.approx(199, abs=1)          # not 319: the surface tail is left out
    assert row["t_range"] < 10.5 and row["t_min"] > 17.9        # the 31 degC surface frames do not widen the range



def _conditions_file(tmp_path, monkeypatch, **cols):
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    d = DSL.pp.product_dir(CRUISE, "nitrate_qc")
    d.mkdir(parents=True, exist_ok=True)
    n = len(next(iter(cols.values())))
    t0 = pd.Timestamp("2026-04-16T16:27:19Z")
    pd.DataFrame({"utc_time": [(t0 + pd.Timedelta(seconds=i)).isoformat() for i in range(n)], **cols}
                 ).to_csv(d / f"{CRUISE}_CTD_01_nitrate_QC.csv", index=False)
    return DSL.cast_conditions(CRUISE).iloc[0]


def test_cast_conditions_without_a_pressure_column_keep_every_leg_frame(tmp_path, monkeypatch):
    row = _conditions_file(tmp_path, monkeypatch, leg=["down"] * 50 + ["up"] * 50,
                           temp_c=np.r_[np.linspace(28, 18, 50), np.linspace(18, 28, 50)])
    assert row["duration"] == pytest.approx(99, abs=1)


def test_cast_conditions_leave_out_frames_without_pressure(tmp_path, monkeypatch):
    z = np.r_[np.linspace(2, 60, 50), np.linspace(60, 2, 50), np.full(30, np.nan)]
    row = _conditions_file(tmp_path, monkeypatch, leg=["down"] * 50 + ["up"] * 80, pressure_db=z,
                           temp_c=np.r_[np.linspace(28, 18, 50), np.linspace(18, 28, 50), np.full(30, 35.0)])
    assert row["duration"] == pytest.approx(99, abs=1) and row["t_range"] < 10.5


def test_a_cast_that_never_goes_below_the_surface_gets_no_conditions(tmp_path, monkeypatch):
    row = _conditions_file(tmp_path, monkeypatch, leg=["down"] * 20 + ["up"] * 20, pressure_db=np.full(40, 0.6),
                           temp_c=np.full(40, 29.0))
    assert np.isnan(row["duration"]) and np.isnan(row["t_range"]) and np.isnan(row["t_min"])



def test_a_frame_at_exactly_the_threshold_is_left_out(tmp_path, monkeypatch):
    z = np.r_[np.full(10, DSL.SURFACE_DBAR), np.linspace(2, 60, 40), np.linspace(60, 2, 40)]
    row = _conditions_file(tmp_path, monkeypatch, leg=["down"] * 50 + ["up"] * 40, pressure_db=z,
                           temp_c=np.r_[np.full(10, 33.0), np.linspace(28, 18, 40), np.linspace(18, 28, 40)])
    assert row["duration"] == pytest.approx(79, abs=1) and row["t_range"] < 10.5


def test_cast_conditions_without_a_leg_column_count_every_frame_by_depth(tmp_path, monkeypatch):
    z = np.r_[np.linspace(2, 60, 50), np.linspace(60, 2, 50), np.full(20, 0.0)]
    row = _conditions_file(tmp_path, monkeypatch, pressure_db=z,
                           temp_c=np.r_[np.linspace(28, 18, 50), np.linspace(18, 28, 50), np.full(20, 31.0)])
    assert row["duration"] == pytest.approx(99, abs=1)
