"""SUNA frames onto the CTD's cast record by time (step02_suna_colocation), as logged and with the clock corrected.

Every SUNA frame gets the CTD pressure, temperature and conductivity interpolated to its time, the cast it falls in,
and its leg (down before the cast's deepest scan, up after). Two sets of those columns are written:

  as logged         pressure_db, temp_C, cond_Sm, leg: at the frame's time stamp, uncorrected. step04_suna_time_lag
                    measures the raw SUNA-to-CTD lag from these, and step02b applies the clock itself, so they stay
                    exactly what they were before Dec 2026.
  clock-corrected   pressure_db_clock, temp_C_clock, cond_Sm_clock, leg_clock: at the time the frame was really
                    taken, time stamp + suna_time_offset_s (metadata/suna_time_offsets.csv, suncat.suna_clock).
                    Every analysis of the profiles reads these (clock_view), so none of them can mistake a clock
                    error for the sensor: on P45_07 the SUNA stamped 16 s late, which at 0.5 to 1 m/s puts the down-
                    and up-cast 16 to 32 m of travel apart in time and reads as hysteresis.

A frame belongs to a cast if its logged OR its corrected time falls inside the cast's CTD record. Frames inside only
by the logged time get no clock-corrected values, frames inside only by the corrected time no logged ones (NaN
pressure, empty leg): for a SUNA stamping 16 s late, the last 16 s of the up-cast, near the surface, are stamped after
the CTD record ends and would otherwise be lost from the corrected profile. Every frame inside by its logged time keeps
exactly the as-logged values written before Dec 2026. Without an offsets file the two sets are equal (offset 0).

colocate()     frames -> frames with both column sets, and a per-cast diagnostic
clock_view()   the frames with the clock-corrected columns in the places the analyses read (pressure_db, leg, ...)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from suncat.timeutil import epoch_seconds

CHANNELS = ("pressure_db", "temp_C", "cond_Sm")
CLOCK_COLS = tuple(f"{c}_clock" for c in CHANNELS) + ("leg_clock",)


def _epoch(s) -> np.ndarray:
    return np.asarray(epoch_seconds(pd.Series(s)), float)


def _interp_at(cep: np.ndarray, values: dict, t: np.ndarray, max_gap_s: float) -> dict:
    """Linear interpolation of each CTD channel to times t; pressure NaN where the nearest CTD scan is too far."""
    idx = np.clip(np.searchsorted(cep, t), 1, len(cep) - 1)
    lo, hi = cep[idx - 1], cep[idx]
    w = (t - lo) / np.where(hi - lo == 0, 1, hi - lo)
    out = {k: v[idx - 1] * (1 - w) + v[idx] * w for k, v in values.items()}
    near = np.minimum(np.abs(t - lo), np.abs(t - hi))
    out["pressure_db"] = np.where(near > max_gap_s, np.nan, out["pressure_db"])
    return out


def colocate(suna: pd.DataFrame, casts: dict, offsets: dict | None = None, cast_pad_s: float = 0.0,
             max_match_gap_s: float = 5.0):
    """Co-locate SUNA frames with CTD casts.

    suna:    frames with time_utc (naive UTC), nitrate_uM, L1_clean (others are carried).
    casts:   {cast_id: DataFrame(time_utc, pressure_db, temp_C, cond_Sm)} in time order.
    offsets: {cast_id: seconds ADDED to the SUNA time} (suncat.suna_clock.load_offsets); missing casts get 0.
    Returns (frames, diag). diag has, per cast, the SUNA nitrate maximum minus the CTD pressure maximum, as logged
    (suna_minus_ctd_s) and corrected (suna_minus_ctd_s_clock): a rough check only, the lag is measured in step04.
    """
    offsets = offsets or {}
    st = suna.copy().reset_index(drop=True)
    st_ep = _epoch(st["time_utc"])
    for c in CHANNELS + CLOCK_COLS[:-1]:
        st[c] = np.nan
    st["cast"], st["in_cast"], st["leg"], st["leg_clock"] = "", False, "", ""
    st["suna_time_offset_s"] = np.nan
    clean = st["L1_clean"].astype(str).str.strip().str.lower().isin(["true", "1", "1.0"]).to_numpy() \
        if "L1_clean" in st else np.ones(len(st), bool)
    no3 = pd.to_numeric(st.get("nitrate_uM", pd.Series(np.nan, index=st.index)), errors="coerce").to_numpy(float)
    diag = []
    for cid, c in casts.items():
        cep = _epoch(c["time_utc"])
        if len(cep) < 2:
            continue
        vals = {k: pd.to_numeric(c[k], errors="coerce").to_numpy(float) if k in c else np.full(len(cep), np.nan)
                for k in CHANNELS}
        t0, t1 = cep[0] - cast_pad_s, cep[-1] + cast_pad_s
        off = float(offsets.get(cid, 0.0))
        logged_in = (st_ep >= t0) & (st_ep <= t1)
        sel = logged_in | ((st_ep + off >= t0) & (st_ep + off <= t1))
        if not sel.any():
            continue
        ii = np.where(sel)[0]
        t_bottom = cep[int(np.nanargmax(vals["pressure_db"]))]
        raw = _interp_at(cep, vals, st_ep[ii], max_match_gap_s)
        lin = logged_in[ii]                         # False: in the cast only once the clock is corrected
        tc = st_ep[ii] + off
        cor = _interp_at(cep, vals, tc, max_match_gap_s)
        outside = (tc < cep[0]) | (tc > cep[-1])
        for k in CHANNELS:
            st.loc[ii, k] = np.where(lin, raw[k], np.nan)
            st.loc[ii, f"{k}_clock"] = np.where(outside, np.nan, cor[k])
        st.loc[ii, "cast"] = cid
        st.loc[ii, "in_cast"] = True
        st.loc[ii, "leg"] = np.where(~lin, "", np.where(st_ep[ii] <= t_bottom, "down", "up"))
        st.loc[ii, "leg_clock"] = np.where(outside, "", np.where(tc <= t_bottom, "down", "up"))
        st.loc[ii, "suna_time_offset_s"] = off
        ok = lin & clean[ii] & np.isfinite(no3[ii])
        if ok.sum() > 5:
            t_nmax = st_ep[ii][ok][int(np.nanargmax(no3[ii][ok]))]
            diag.append(dict(cast=cid, n_suna=int(sel.sum()), n_clean=int(clean[ii].sum()),
                             p_max_db=round(float(np.nanmax(vals["pressure_db"])), 1),
                             suna_time_offset_s=off,
                             suna_minus_ctd_s=round(t_nmax - t_bottom, 1),
                             suna_minus_ctd_s_clock=round(t_nmax + off - t_bottom, 1)))
    return st, pd.DataFrame(diag)


def clock_view(frames: pd.DataFrame):
    """(frames, note): the co-located frames with pressure_db, temp_C, cond_Sm and leg taken from the clock-corrected
    columns, so code written for the logged columns analyses the corrected profiles unchanged. The logged values
    are kept as pressure_db_logged and leg_logged. A product written before Dec 2026 has no clock columns: it is
    returned as it is, and the note says so (rerun step02_suna_colocation)."""
    if not set(CLOCK_COLS) <= set(frames.columns):
        return frames, ("no clock-corrected columns in this co-located product (written before Dec 2026): SUNA "
                        "times as logged; rerun step02_suna_colocation")
    v = frames.copy()
    for k in CHANNELS + ("leg",):
        v[f"{k}_logged"] = v[k]
        v[k] = v[f"{k}_clock"]
    v["leg"] = v["leg"].fillna("").astype(str).replace("nan", "")
    off = pd.to_numeric(v.get("suna_time_offset_s"), errors="coerce")
    vals = sorted(set(np.round(off.dropna(), 3))) if off is not None else []
    if not vals or vals == [0.0]:
        note = "clock offset 0 for every cast (no metadata/suna_time_offsets.csv, or it states 0)"
    else:
        span = f"{vals[0]:+g} s" if len(vals) == 1 else f"{vals[0]:+g} to {vals[-1]:+g} s"
        note = f"clock-corrected: offset {span} added to the SUNA time (metadata/suna_time_offsets.csv)"
    return v, note
