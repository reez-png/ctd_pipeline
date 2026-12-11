"""Whether a SUNA frame can take its CTD values from the nearest CTD record in time.

step03 gives every SUNA frame the temperature, salinity and pressure of the nearest second of the CTD 1 s record.
Where that record has a hole, the nearest second can be far away: a hold (P45_07's 2-minute stops at 11 dbar) is
harmless, since the package stayed at one depth, but a hole across a moving stretch is not. On P45_06 CTD_04,
reprocessed in Dec 2026 with a 1 s Bin Average that left out Loop-Edit-flagged scans, up-cast frames at 90 dbar
took 1.1 dbar from a second 320 s away. `trusted` keeps a frame's CTD values only when the nearest record is close
in time, or when the records either side of the hole read the same pressure (a hold).
"""
from __future__ import annotations

import numpy as np


def trusted(ctd_t_ns, ctd_p, frame_t_ns, max_gap_s: float = 5.0, hold_db: float = 1.0) -> np.ndarray:
    """Boolean per frame: True where its nearest CTD record may be used.

    ctd_t_ns, frame_t_ns: times as int64 nanoseconds (ctd sorted ascending); ctd_p: pressure (dbar) per record.
    A frame is trusted if a CTD record lies within `max_gap_s` of it, or if the records just before and just after
    it both exist and differ in pressure by at most `hold_db` (the package held still across the hole). Frames
    before the first or after the last record are trusted only within `max_gap_s`."""
    t = np.asarray(ctd_t_ns, dtype="int64")
    p = np.asarray(ctd_p, dtype=float)
    f = np.asarray(frame_t_ns, dtype="int64")
    if t.size == 0:
        return np.zeros(f.size, bool)
    j = np.searchsorted(t, f)                       # first record at or after each frame
    before = np.clip(j - 1, 0, t.size - 1)
    after = np.clip(j, 0, t.size - 1)
    gap_b = np.where(j > 0, (f - t[before]) / 1e9, np.inf)
    gap_a = np.where(j < t.size, (t[after] - f) / 1e9, np.inf)
    near = np.minimum(np.abs(gap_b), np.abs(gap_a)) <= max_gap_s
    inside = (j > 0) & (j < t.size)
    hold = inside & (np.abs(p[after] - p[before]) <= hold_db)
    return near | hold
