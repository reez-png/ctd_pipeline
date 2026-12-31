"""Sea-Bird's Align CTD and Cell Thermal Mass, reproduced in Python so their settings can be tuned.

Checked against SBE Data Processing 7.26.7 on P45_06, P45_07 and P45_08 (52 casts, Dec 2026): from the
Filter-stage files, temperature aligned by 0.5 s and by 0.575 s matched the Align_CTD files, and conductivity
corrected with alpha 0.03 / 1/beta 7, 0.04 / 8 and 0.015 / 9 matched the Cell_tm files, both to the printed
precision. The one exception is the last two or three scans of a record, after the cast and out of the water,
where Align has no temperature to give: Sea-Bird leaves conductivity there uncorrected (at a whole-scan advance
this function does the same; at a fractional one a few such scans still differ). docs/VALIDATION.md, "Temperature
alignment and Cell Thermal Mass".
"""
from __future__ import annotations

import numpy as np

BAD_FLAG = -9.990e-29


def is_bad(v) -> np.ndarray:
    """Sea-Bird's bad flag (-9.990e-29) or a missing value. The flag is close to 0, so a test like v > -90
    does not catch it."""
    v = np.asarray(v, float)
    return ~np.isfinite(v) | (np.abs(v - BAD_FLAG) < 1e-31)


def align(t, x, advance_s: float) -> np.ndarray:
    """Align CTD: the value at time t becomes the one measured at t + advance_s, linear between scans
    (Sea-Bird interpolates a fractional advance the same way). NaN where t + advance_s is past the record."""
    t = np.asarray(t, float)
    x = np.where(is_bad(x), np.nan, np.asarray(x, float))
    return np.interp(t + advance_s, t, x, left=np.nan, right=np.nan)


def cell_thermal_mass(C, T, dt: float, alpha: float, inv_beta: float) -> np.ndarray:
    """Cell Thermal Mass, as in the SBE Data Processing manual:

        a = 2 alpha / (dt beta + 2),  b = 1 - 2 a / alpha,  dcdT = 0.1 (1 + 0.006 (T - 20))
        ctm[n] = -b ctm[n-1] + a dcdT (T[n] - T[n-1]),  corrected C = C + ctm      (C in S/m, T in degC)

    with beta = 1 / inv_beta. T is the aligned temperature; where it is missing (NaN) conductivity is left as
    it was and the filter carries on with no change in temperature. alpha 0 returns C unchanged."""
    from scipy.signal import lfilter

    C = np.asarray(C, float)
    T = np.asarray(T, float)
    if alpha == 0:
        return C.copy()
    beta = 1.0 / inv_beta
    a = 2 * alpha / (dt * beta + 2)
    b = 1 - 2 * a / alpha
    ok = np.isfinite(T)
    if not ok.any():
        return C.copy()
    idx = np.where(ok, np.arange(len(T)), 0)                   # carry the last temperature over gaps
    np.maximum.accumulate(idx, out=idx)
    Tf = T[idx]
    Tf[: np.argmax(ok)] = T[np.argmax(ok)]
    dT = np.diff(Tf, prepend=Tf[0])
    ctm = lfilter([a], [1.0, b], 0.1 * (1 + 0.006 * (Tf - 20)) * dT)
    return np.where(ok, C + ctm, C)
