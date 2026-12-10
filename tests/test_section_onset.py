"""Section start (suncat.section.final_descent_start) on planted casts, beside the rule it replaces.

Each cast is built at 4 Hz (the SBE 19plus rate) from segments: deck, entry, soak, return towards the surface,
descent to the bottom, up-cast. The old rule's two failures, seen on P45_06 to P45_08, are planted and shown: a
pause mid-descent (it started there) and a stall at the bottom (it fell back to 8 dbar)."""
from __future__ import annotations

import numpy as np
import pytest

from suncat.section import final_descent_start, legacy_descent_onset

FS = 4.0


def seg(p0, p1, seconds, heave=0.0, period=8.0, phase=0.0):
    n = int(round(seconds * FS))
    t = np.arange(n) / FS
    return np.linspace(p0, p1, n) + heave * np.sin(2 * np.pi * t / period + phase)


def cast(*segments, noise=0.01, seed=0):
    p = np.concatenate(segments)
    return p + np.random.default_rng(seed).normal(0, noise, p.size)


def test_clean_cast_starts_at_the_surface_turn():
    p = cast(seg(-0.1, -0.1, 30), seg(0, 8, 20), seg(8, 8, 60), seg(8, 1, 15), seg(1, 1, 10),
             seg(1, 88, 180), seg(88, 0, 200))
    start, info = final_descent_start(p, FS)
    assert p[start] < 1.6 and info["stop"] == "soak or dip" and 6 < info["soak_db"] < 9
    turn = int((30 + 20 + 60 + 15 + 10) * FS)                       # last scan before the descent
    assert abs(start - turn) <= 2 * FS


def test_pause_mid_descent_no_longer_starts_the_section_there():
    p = cast(seg(-0.1, -0.1, 30), seg(0, 8, 20), seg(8, 8, 60), seg(8, 1, 15), seg(1, 1, 10),
             seg(1, 70, 140), seg(70, 70, 30), seg(70, 88, 40), seg(88, 0, 200))
    start, _ = final_descent_start(p, FS)
    assert p[start] < 1.6
    assert p[legacy_descent_onset(p, FS)] > 60                        # the old rule started at the pause


def test_bottom_stall_no_longer_falls_back_to_8_dbar():
    p = cast(seg(-0.1, -0.1, 30), seg(0, 8, 20), seg(8, 8, 60), seg(8, 1, 15), seg(1, 1, 10),
             seg(1, 100, 200), seg(100, 100, 40), seg(100, 0, 220), noise=0.03)
    start, _ = final_descent_start(p, FS)
    assert p[start] < 1.6
    assert 7.5 < p[legacy_descent_onset(p, FS)] < 8.0                 # the old fallback: the 8 dbar crossing


def test_heave_and_a_mid_water_loop_are_kept_for_loop_edit():
    p = cast(seg(-0.1, -0.1, 30), seg(0, 8, 20), seg(8, 8, 60), seg(8, 1, 15), seg(1, 1, 10),
             seg(1, 50, 100, heave=0.8), seg(50, 42, 15), seg(42, 120, 160, heave=0.8), seg(120, 0, 260))
    start, info = final_descent_start(p, FS)
    assert p[start] < 2.5                                             # heave near the turn moves it a little
    assert info["largest_rise_db"] > 6                                # the 8 m loop is inside the section


def test_no_soak_starts_where_the_package_enters_the_water():
    p = cast(seg(-0.1, -0.1, 40), seg(0, 60, 120), seg(60, 0, 130))
    start, info = final_descent_start(p, FS)
    assert info["stop"] == "start of record"
    assert abs(start - 40 * FS) <= 2 * FS


def test_soak_with_no_return_starts_after_the_soak():
    p = cast(seg(-0.1, -0.1, 30), seg(0, 6, 15), seg(6, 6, 60), seg(6, 80, 150), seg(80, 0, 170))
    start, info = final_descent_start(p, FS)
    assert info["stop"] == "soak, no return" and 5.5 < info["soak_db"] < 6.5
    assert 5.5 < p[start] < 7.0 and start >= int((30 + 15 + 55) * FS)


def test_shallow_cast():
    p = cast(seg(-0.1, -0.1, 20), seg(0, 5, 10), seg(5, 5, 45), seg(5, 0.8, 10), seg(0.8, 0.8, 5),
             seg(0.8, 21, 45), seg(21, 0, 50))
    start, info = final_descent_start(p, FS)
    assert p[start] < 1.4 and info["stop"] == "soak or dip"


def test_guards():
    assert final_descent_start(np.array([]), FS)[0] == 0
    assert final_descent_start(np.full(10, np.nan), FS)[0] == 0
    p = cast(seg(0, 8, 20), seg(8, 8, 30), seg(8, 1, 10), seg(1, 40, 80), seg(40, 0, 80))
    p[300:305] = np.nan                                              # a gap inside the descent
    start, info = final_descent_start(p, FS)
    assert np.isfinite(info["p_start"]) and p[start] < 1.6


def test_shallow_cast_with_a_soak_starts_after_the_soak_not_at_the_first_5_dbar_crossing():
    # P45_07 casts 24 to 26: 21 to 34 m deep, soak near 11 m. The old floor started at the first 5 dbar crossing,
    # on the way down to the soak; the new start is the near-surface turn after it.
    p = cast(seg(-0.1, -0.1, 20), seg(0, 11, 20), seg(11, 11, 60), seg(11, 1, 20), seg(1, 1, 5),
             seg(1, 30, 60), seg(30, 0, 60))
    start, info = final_descent_start(p, FS)
    assert p[start] < 1.6 and start > int((20 + 20 + 60) * FS)
    imax = int(np.argmax(p)); first5 = int(np.where(p[:imax + 1] >= 5.0)[0][0])
    assert first5 < int((20 + 20) * FS)                                # the old floor's start: before the soak
