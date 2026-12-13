"""Bins to blank in a cast's 1 m products, for a known instrument problem: `metadata/ctd_bad_bins.csv`.

One row per problem, written by hand after looking at the data:

    cast_id,from_dbar,to_dbar,variables,reason
    P45_08_CTD_09,70.5,80,all,"bottom contact: sediment in the conductivity cell"

- from_dbar, to_dbar: the pressure range, both ends included (to_dbar may be past the cast's deepest bin).
- variables: "all" (every measured column), or column-name patterns separated by ";" and matched anywhere in the
  name, case ignored ("sal;sigma;density" blanks salinity and density but keeps temperature).
- reason: plain words; it is written into the products beside the blanked bins.

Pressure, depth, time, scan counts, cast and cruise ids and flags are never blanked, so the bin stays in the file
with its depth and the reason. The Sea-Bird .cnv files are not changed: they stay the record of what the
instrument gave, and the blanking happens where steps 04 to 08 read them. A cast with no row is returned unchanged,
without a reason column, so cruises without bad bins keep their products byte for byte.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

FILENAME = "ctd_bad_bins.csv"
COLUMNS = ("cast_id", "from_dbar", "to_dbar", "variables", "reason")
REASON_COLUMN = "bad_bin_reason"
# Columns that locate a bin rather than measure something: never blanked.
PROTECTED = re.compile(r"^(cast|cruise|pressure|ctd_pressure|pr[a-z]?m$|depth|dep[sf]m$|time|scan|nbin|ctd_n_scans|"
                       r"flag$|" + REASON_COLUMN + r")", re.I)
PRESSURE = re.compile(r"^(pressure_db|pr[a-z]?m)$", re.I)


def read_bad_bins(metadata_dir: str | Path) -> pd.DataFrame:
    """The rules in `<metadata_dir>/ctd_bad_bins.csv`; an empty table when the file is absent.
    Raises ValueError on a missing column or a range that is not numbers with from_dbar <= to_dbar."""
    f = Path(metadata_dir) / FILENAME
    if not f.exists():
        return pd.DataFrame(columns=list(COLUMNS))
    d = pd.read_csv(f, dtype=str, keep_default_na=False, comment="#")
    d.columns = [c.strip().lower() for c in d.columns]
    missing = [c for c in COLUMNS if c not in d.columns]
    if missing:
        raise ValueError(f"{f}: missing column(s) {missing}; expected {list(COLUMNS)}")
    d = d[list(COLUMNS)].apply(lambda s: s.str.strip())
    d = d[d["cast_id"] != ""].reset_index(drop=True)
    for c in ("from_dbar", "to_dbar"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    bad = d[d["from_dbar"].isna() | d["to_dbar"].isna() | (d["from_dbar"] > d["to_dbar"])]
    if len(bad):
        raise ValueError(f"{f}: rows {[int(i) + 2 for i in bad.index]} need numbers with from_dbar <= to_dbar")
    d.loc[d["variables"] == "", "variables"] = "all"
    return d


def _pressure(df: pd.DataFrame) -> str:
    for c in df.columns:
        if PRESSURE.match(str(c)):
            return c
    raise ValueError(f"no pressure column (pressure_db, prdM, prDM, prSM) among {list(df.columns)}")


def _targets(columns, variables: str) -> list:
    free = [c for c in columns if not PROTECTED.match(str(c))]
    if variables.strip().lower() == "all":
        return free
    pats = [p.strip() for p in variables.split(";") if p.strip()]
    return [c for c in free if any(re.search(p, str(c), re.I) for p in pats)]


def mask_bad_bins(df: pd.DataFrame, cast_id: str, rules: pd.DataFrame | None,
                  pressure_col: str | None = None) -> tuple[pd.DataFrame, int]:
    """A copy of one cast's 1 m table with the rules for cast_id applied, and the number of bins touched.
    Blanked values become NaN (missing for text and flag columns). When a rule applies, a `bad_bin_reason` column
    holds the reason on the touched bins and is empty elsewhere; with no rule for this cast, df comes back as is."""
    if rules is None or len(rules) == 0:
        return df, 0
    mine = rules[rules["cast_id"] == cast_id]
    if mine.empty:
        return df, 0
    pcol = pressure_col or _pressure(df)
    p = pd.to_numeric(df[pcol], errors="coerce").to_numpy(float)
    out = df.copy()
    reason = pd.Series([""] * len(out), index=out.index, dtype=object)
    touched = np.zeros(len(out), bool)
    for _, r in mine.iterrows():
        rows = (p >= float(r["from_dbar"])) & (p <= float(r["to_dbar"]))
        if not rows.any():
            continue
        for c in _targets(out.columns, str(r["variables"])):
            # Keep each column's type for the bins left alone: counts stay whole numbers, flags stay flags.
            if pd.api.types.is_bool_dtype(out[c]):
                out[c] = out[c].astype("boolean")
            elif pd.api.types.is_integer_dtype(out[c]):
                out[c] = out[c].astype("Int64")
            elif not pd.api.types.is_numeric_dtype(out[c]):
                out[c] = out[c].astype(object)
            out.loc[rows, c] = pd.NA if not pd.api.types.is_float_dtype(out[c]) else np.nan
        reason[rows] = [f"{a}; {r['reason']}" if a else str(r["reason"]) for a in reason[rows]]
        touched |= rows
    if touched.any():
        out[REASON_COLUMN] = reason.to_numpy()
    return out, int(touched.sum())
