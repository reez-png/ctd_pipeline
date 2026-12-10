"""suncat.nitrate.colocation: the as-logged columns are what step02_suna_colocation wrote before Dec 2026, and the
clock-corrected ones put a late-stamping SUNA back on the right pressure."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from suncat.nitrate import colocation as CO

T0 = pd.Timestamp("2026-12-02 10:00:00")


def _cast(n=600, w=0.5):
    t = np.arange(n, dtype=float)
    p = np.where(t <= n / 2, w * t, w * (n - t))                 # down to 150 dbar at t = 300 s, back up
    return pd.DataFrame({"time_utc": T0 + pd.to_timedelta(t, unit="s"), "pressure_db": p,
                         "temp_C": 28 - 0.1 * p, "cond_Sm": 5.5 - 0.001 * p})


def _suna(late_s=16.0, n=600):
    """Frames of a SUNA whose clock stamps late_s late, reading nitrate = pressure / 10 at the true time."""
    t_true = np.arange(5.0, n - 5.0, 1.0)
    p_true = np.where(t_true <= n / 2, 0.5 * t_true, 0.5 * (n - t_true))
    return pd.DataFrame({"time_utc": T0 + pd.to_timedelta(t_true + late_s, unit="s"), "nitrate_uM": p_true / 10,
                         "L1_clean": True})


def test_clock_columns_undo_a_late_clock():
    fr, diag = CO.colocate(_suna(16.0), {"C1": _cast()}, {"C1": -16.0})
    inside = fr[fr["pressure_db_clock"].notna()]
    # nitrate = pressure / 10 at the true time: exact on the corrected pressure, off on the logged one
    assert np.allclose(inside["nitrate_uM"], inside["pressure_db_clock"] / 10, atol=1e-9)
    assert (fr["nitrate_uM"] - fr["pressure_db"] / 10).abs().max() > 0.5
    assert set(fr.loc[fr["in_cast"], "suna_time_offset_s"]) == {-16.0}
    assert diag.loc[0, "suna_minus_ctd_s"] == pytest.approx(16.0, abs=1.0)
    assert diag.loc[0, "suna_minus_ctd_s_clock"] == pytest.approx(0.0, abs=1.0)


def test_legs_follow_the_corrected_time():
    fr, _ = CO.colocate(_suna(16.0), {"C1": _cast()}, {"C1": -16.0})
    v, note = CO.clock_view(fr)
    assert "clock-corrected" in note and "-16 s" in note
    ok = v["pressure_db"].notna()
    # with the clock corrected, the legs split exactly at the deepest point: nitrate is the same function of pressure
    down, up = v[ok & (v["leg"] == "down")], v[ok & (v["leg"] == "up")]
    assert np.allclose(down["nitrate_uM"], down["pressure_db"] / 10) and np.allclose(up["nitrate_uM"], up["pressure_db"] / 10)
    assert (v["leg_logged"] != v["leg"]).sum() >= 15            # about 16 frames change leg near the bottom


def test_no_offset_leaves_both_sets_equal_and_logged_columns_as_before():
    fr, _ = CO.colocate(_suna(0.0), {"C1": _cast()}, None)
    assert np.allclose(fr["pressure_db"], fr["pressure_db_clock"], equal_nan=True)
    assert (fr["leg"] == fr["leg_clock"]).all()
    assert "offset 0" in CO.clock_view(fr)[1]


def test_old_product_without_clock_columns_is_returned_as_is():
    old = pd.DataFrame({"cast": ["C1"], "leg": ["down"], "pressure_db": [1.0], "nitrate_uM": [0.1], "L1_clean": [True]})
    v, note = CO.clock_view(old)
    assert v is old and "rerun step02_suna_colocation" in note


def test_frames_outside_every_cast_are_kept_unmatched():
    s = _suna(0.0)
    extra = pd.DataFrame({"time_utc": [T0 - pd.Timedelta(hours=1)], "nitrate_uM": [0.0], "L1_clean": [True]})
    fr, _ = CO.colocate(pd.concat([extra, s], ignore_index=True), {"C1": _cast()})
    assert not fr.loc[0, "in_cast"] and fr.loc[0, "cast"] == "" and np.isnan(fr.loc[0, "pressure_db_clock"])


def test_late_clock_keeps_the_last_upcast_frames_in_the_corrected_profile():
    fr, _ = CO.colocate(_suna(16.0), {"C1": _cast()}, {"C1": -16.0})
    # frames truly taken in the last 16 s of the cast are stamped after the CTD record ends: in the cast by their
    # corrected time only, with no logged values
    only_clock = fr["in_cast"] & fr["pressure_db"].isna() & fr["pressure_db_clock"].notna()
    assert only_clock.sum() == 11                            # true times 584 to 594 s, stamped after 599 s
    assert (fr.loc[only_clock, "leg"] == "").all() and (fr.loc[only_clock, "leg_clock"] == "up").all()
    assert fr["pressure_db_clock"].min() < 5                  # the corrected up-cast reaches the surface
