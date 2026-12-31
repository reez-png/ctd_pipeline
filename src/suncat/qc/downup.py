"""Down-cast against up-cast salinity at the same temperature: the yardstick for temperature alignment and
Cell Thermal Mass.

The thermal-mass error has opposite signs on the two legs. Going down into colder water the warm cell makes
salinity read high; coming up into warmer water it reads low. A temperature that lags conductivity does the
reverse. So in the thermocline, down minus up salinity at the same temperature is positive with too little
correction (or too much temperature advance) and negative with too much (or too little advance); the better
setting leaves the smaller difference. Matching the legs on temperature, not pressure, takes out most of what
internal waves move between them; what is left varies from cast to cast, so compare settings by the median over
casts, and the same casts under each setting.

Per cast: the record is split at the deepest point; points above SURFACE_DBAR and within TURN_S of the bottom
are dropped; each leg's salinity is interpolated onto a temperature grid (GRID_C steps) over the range both legs
cover, leaving out grid points in a gap of more than MAX_GAP_C between neighbouring temperatures on either leg;
grid points where the down leg's |dT/dp| > STRONG count as thermocline.
"""
from __future__ import annotations

import numpy as np

SURFACE_DBAR, TURN_S = 3.0, 10.0
GRID_C, MAX_GAP_C, STRONG = 0.05, 0.5, 0.1


def on_grid(x, y, grid, max_gap: float) -> np.ndarray:
    """y(x) on grid; x need not be monotonic (sorted, equal x averaged). NaN outside x's range or in a gap."""
    x, y, grid = np.asarray(x, float), np.asarray(y, float), np.asarray(grid, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    out = np.full(grid.shape, np.nan)
    if len(x) < 2:
        return out
    xs, inv = np.unique(x, return_inverse=True)
    ys = np.bincount(inv, weights=y) / np.bincount(inv)
    if len(xs) < 2:
        return out
    inside = (grid >= xs[0]) & (grid <= xs[-1])
    out[inside] = np.interp(grid[inside], xs, ys)
    j = np.clip(np.searchsorted(xs, grid), 1, len(xs) - 1)
    out[(xs[j] - xs[j - 1]) > max_gap] = np.nan
    return out


def bin_seconds(t, *cols, width: float = 1.0):
    """Mean of each column in time bins of `width` seconds (floor of t / width), empty bins dropped; t first."""
    t = np.asarray(t, float)
    b = np.floor(t / width).astype("int64")
    b -= b.min()
    n = np.bincount(b)
    keep = n > 0
    mean = lambda v: (np.bincount(b, weights=np.asarray(v, float)) / np.where(n > 0, n, 1))[keep]
    return tuple(mean(v) for v in (t, *cols))


def downup_metrics(t, p, T, S) -> dict:
    """Down minus up salinity of one cast (time, pressure, temperature, salinity, one point per row, e.g. 1 s
    bins). Keys: th_signed, th_abs (mean over the thermocline grid points), all_signed, all_abs (over every
    grid point), p_abs (mean |down - up| on a 1 dbar pressure grid, noisier), n_th. NaN when the cast lacks
    a usable down leg, up leg or thermocline."""
    nan = dict(th_signed=np.nan, th_abs=np.nan, all_signed=np.nan, all_abs=np.nan, p_abs=np.nan, n_th=0)
    t, p, T, S = (np.asarray(v, float) for v in (t, p, T, S))
    ok = np.isfinite(t) & np.isfinite(p) & np.isfinite(T) & np.isfinite(S)
    t, p, T, S = t[ok], p[ok], T[ok], S[ok]
    if len(t) < 30:
        return nan
    i = int(np.argmax(p))
    keep = (p > SURFACE_DBAR) & (np.abs(t - t[i]) > TURN_S)
    idx = np.arange(len(t))
    dn, up = keep & (idx < i), keep & (idx > i)
    if dn.sum() < 10 or up.sum() < 10:
        return nan
    lo, hi = max(T[dn].min(), T[up].min()), min(T[dn].max(), T[up].max())
    if hi - lo < 4 * GRID_C:
        return nan
    g = np.arange(np.ceil(lo / GRID_C) * GRID_C, hi, GRID_C)
    d = on_grid(T[dn], S[dn], g, MAX_GAP_C) - on_grid(T[up], S[up], g, MAX_GAP_C)
    pdn = on_grid(T[dn], p[dn], g, MAX_GAP_C)
    with np.errstate(divide="ignore", invalid="ignore"):
        dTdp = np.abs(np.gradient(g, pdn)) if np.isfinite(pdn).sum() > 2 else np.full(g.shape, np.nan)
    okd = np.isfinite(d)
    th = okd & np.isfinite(dTdp) & (dTdp > STRONG)
    pg = np.arange(np.ceil(max(p[dn].min(), p[up].min())), min(p[dn].max(), p[up].max()), 1.0)
    dp = on_grid(p[dn], S[dn], pg, 5.0) - on_grid(p[up], S[up], pg, 5.0)
    mean = lambda v: float(np.mean(v)) if v.size else np.nan
    return dict(th_signed=mean(d[th]), th_abs=mean(np.abs(d[th])), all_signed=mean(d[okd]),
                all_abs=mean(np.abs(d[okd])),
                p_abs=float(np.nanmean(np.abs(dp))) if np.isfinite(dp).any() else np.nan, n_th=int(th.sum()))
