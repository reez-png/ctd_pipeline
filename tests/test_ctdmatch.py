"""suncat.ctdmatch.trusted: a SUNA frame keeps its nearest CTD values only across a short gap or a hold."""
import numpy as np

from suncat.ctdmatch import trusted

S = 1_000_000_000


def test_short_gap_hold_and_moving_hole():
    t = np.r_[np.arange(0, 100), np.arange(220, 300), np.arange(700, 800)] * S       # holes at 100-220 and 300-700
    p = np.r_[np.linspace(0, 50, 100), np.full(80, 50.2), np.linspace(1, 0, 100)]    # 50 -> 50.2: a hold; 50.2 -> 1: moving
    f = np.array([50, 103, 160, 250, 500, 702, 900]) * S
    ok = trusted(t, p, f)
    assert ok.tolist() == [True, True, True, True, False, True, False]


def test_empty_record_trusts_nothing():
    assert not trusted(np.array([], dtype="int64"), np.array([]), np.array([0, S])).any()
