"""Motion-based cast sectioning for suncat.

Finds the descent onset by motion, not a fixed depth line, so the surface soak, the equilibration
dip and any flat plateau are excluded while the full descent (including its shallow top) is kept.
Consolidates the byte-identical _descent_start / descent_start used in step00b and step00c; each
notebook keeps a thin wrapper that sets the smoothing window its own way (scans directly, or
seconds x sample-rate).
"""
from __future__ import annotations
import numpy as np
import pandas as pd


def descent_start(pv, win, min_drop: float = 0.10):
    """Positional (start, imax) of the true descent for a pressure array `pv`.

    Walking back from the deepest scan, keep every scan still genuinely descending (smoothed pressure
    rising by more than `min_drop` dbar over the next `win` scans), so the soak, dip and any flat
    plateau are dropped while the full descent is kept. `win` is the smoothing window in SCANS.
    start = descent onset; imax = deepest scan.
    """
    win = int(win)
    pv = np.asarray(pv, float)
    if pv.size == 0 or np.isnan(pv).all():
        return 0, 0
    imax = int(np.nanargmax(pv))
    if imax < win + 1:
        return 0, imax
    seg = pv[:imax + 1]                                   # downcast side only (never peek upcast)
    s = pd.Series(seg).rolling(win, center=True, min_periods=1).median().to_numpy()
    fwd = np.full(len(s), np.nan)
    fwd[:len(s) - win] = s[win:] - s[:len(s) - win]       # pressure gain over the next `win` scans
    descending = np.where(np.isnan(fwd), True, fwd > min_drop)
    i = imax
    while i > 0 and descending[i - 1]:
        i -= 1
    return i, imax


# --------------------------------------------------------------------------------------------------------------
# Section start: the rule step01 used until Dec 2026, and its replacement
# --------------------------------------------------------------------------------------------------------------
LEGACY_SURF_SKIP_DB = 8.0


def legacy_descent_onset(pressure, fs: float, min_drop: float = 0.10, surf_skip_db: float = LEGACY_SURF_SKIP_DB) -> int:
    """step01's Section start until Dec 2026, kept for comparison (tools/section_onset_dryrun.py) and tests.

    Walks back from the deepest scan while the package descends by more than `min_drop` dbar per ~1 s; if that
    gives under 5 s or under 10 dbar of descent it falls back to the last scan shallower than `surf_skip_db`.
    Two failure modes, both seen on P45_06 to P45_08: a pause mid-descent stops the walk-back there (P45_07 cast
    06 started at 114.7 of 130.5 dbar, P45_08 cast 01 at 72.8 of 88.7), and a stall at the bottom sends it to the
    fallback, which starts every such cast at 8 dbar (9 of P45_06's 11 casts)."""
    p = np.asarray(pressure, float)
    if p.size == 0 or np.isnan(p).all():
        return 0
    imax = int(np.nanargmax(p))
    win = max(int(round(fs)), 1)
    if imax < win + 1:
        return 0
    start, _ = descent_start(p, win, min_drop)
    span_db = (p[imax] - p[start]) if imax > start else 0.0
    if (imax - start) < int(5 * fs) or span_db < 10.0:
        below = np.where(p[:imax + 1] < surf_skip_db)[0]
        start = int(below[-1]) if below.size else 0
    return start


def final_descent_start(pressure, fs: float, smooth_s: float = 1.0, return_db: float = 3.0,
                        surface_db: float = 5.0, flat_db: float = 0.2, soak_min_s: float = 30.0,
                        soak_still_mps: float = 0.05, soak_max_db: float = 15.0):
    """(start, info): the first scan of the final descent from near the surface, for Section.

    The CTD is put in, soaked at a few metres while its pump starts, brought back near the surface, then lowered
    to the bottom and recovered. Section keeps [start:]: the descent from that near-surface turn, and the up-cast.

    Rule, on pressure smoothed by a running median over `smooth_s`:
      1. From the deepest scan, walk back keeping the running minimum m of pressure (the shallowest point met so
         far). Pauses, a stall at the bottom and heave do not stop the walk (they never lower m), and a loop or
         reversal in mid-water does not either: the walk only stops where, with m within `surface_db` of the
         surface, the pressure earlier was more than `return_db` deeper than m. That is the soak (or the
         equilibration dip) before the package came back up.
      2. The start is the LAST scan, between that stop and the deepest scan, within `flat_db` of m: the moment
         the package left its shallowest point and descended for good.
      3. If the walk reaches the start of the record (no return to the surface after a soak), the start moves to
         the end of the last still period (|speed| < `soak_still_mps` for at least `soak_min_s`) shallower than
         `soak_max_db` before the deepest scan, if any: a soak with no return, whose data before it ends are not
         trusted.
    info: imax, p_start, p_max, stop ('soak or dip' / 'soak, no return' / 'start of record'), soak_db (the
    deepest point before the near-surface turn, or the still period's depth), and largest_rise_db, the largest upward excursion kept
    within the descent (heave and loops, for Loop Edit to flag)."""
    p = np.asarray(pressure, float)
    info = dict(imax=0, p_start=np.nan, p_max=np.nan, stop="empty", soak_db=np.nan, largest_rise_db=np.nan)
    if p.size == 0 or np.isnan(p).all():
        return 0, info
    pf = pd.Series(p).interpolate(limit_direction="both").to_numpy()
    win = max(int(round(smooth_s * fs)), 1)
    s = pd.Series(pf).rolling(win, center=True, min_periods=1).median().to_numpy()
    imax = int(np.argmax(s))
    back = s[imax::-1]                                   # deepest scan first, walking back in time
    m = np.minimum.accumulate(back)
    stop_at = np.where((m < surface_db) & (back > m + return_db))[0]
    if stop_at.size:
        k = int(stop_at[0]); first = imax - k            # first scan of the near-surface segment
        stop, soak_db = "soak or dip", float(np.max(s[:first + 1]))   # the deepest point before the turn
        m_end = float(m[k - 1]) if k > 0 else float(back[0])
    else:
        first, stop, soak_db, m_end = 0, "start of record", np.nan, float(m[-1])
    seg = s[first:imax + 1]
    start = first + int(np.where(seg <= m_end + flat_db)[0][-1])
    if stop == "start of record":                        # a soak with no return to the surface
        w = np.gradient(s, 1.0 / fs)
        still = (np.abs(w) < soak_still_mps) & (s < soak_max_db)
        still[:start] = False
        still[imax:] = False
        idx = np.where(still)[0]
        if idx.size:
            runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
            long = [r for r in runs if len(r) >= soak_min_s * fs]
            if long:
                start, stop, soak_db = int(long[-1][-1]), "soak, no return", float(np.median(s[long[-1]]))
    kept = s[start:imax + 1]
    info.update(imax=imax, p_start=float(p[start]) if np.isfinite(p[start]) else float(pf[start]),
                p_max=float(s[imax]), stop=stop, soak_db=soak_db,
                largest_rise_db=float(np.max(np.maximum.accumulate(kept) - kept)) if kept.size else 0.0)
    return start, info
