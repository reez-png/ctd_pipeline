"""Compare a cruise's products before and after a reprocessing, file by file, row by row. Reads only.

    Copy-Item -Recurse cruises\\P45_06\\L1, cruises\\P45_06\\L2, cruises\\P45_06\\L3 C:\\snap\\P45_06_before\\
    ... rerun the steps ...
    python tools/compare_products.py C:\\snap\\P45_06_before cruises\\P45_06 [--detail]

Every .csv and .cnv under BEFORE is paired with the same relative path under AFTER (L1, L2 and L3 only; _audit and
_figures are skipped). Rows are matched on a key, not by position, so added rows do not shift the rest:
    .cnv   the bin, for a bin-averaged file (its pressure or time is a mean that moves when the scans in a bin
           change): round(prdM / bin size) for decibar bins, floor(timeS / bin size) for time bins;
           else scan, else timeS / timeJ, else pressure (prdM) when unique, else row order
    .csv   time_utc (with suna_file or cast when needed to be unique), else pressure with cast, else row order
For each file: rows before and after, rows only before (removed), rows only after (added) with their key range,
and on the rows in both, the columns whose values moved (beyond rtol 1e-6, atol 1e-8) with the largest change and
the key range of the moved rows. The summary groups by folder. After the Dec 2026 Section change the expectation is:
rows added at the top of the down-casts (shallow pressures, early times), nothing removed, and shared rows unchanged
except near the old start (Loop Edit's speed window) and in fits that gained bottles.
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")   # fixed-width .cnv fields can touch
RTOL, ATOL = 1e-6, 1e-8
LEVELS = ("L1", "L2", "L3")


def read_cnv(path: Path) -> pd.DataFrame:
    head, body = path.read_text(encoding="latin-1", errors="replace").split("*END*", 1)
    names = [ln.split("=", 1)[1].split(":")[0].strip() for ln in head.splitlines() if ln.startswith("# name ")]
    seen: dict[str, int] = {}
    cols = []
    for n in names:                                          # make duplicate names unique
        seen[n] = seen.get(n, 0) + 1
        cols.append(n if seen[n] == 1 else f"{n}#{seen[n]}")
    rows = [v for v in (NUM.findall(ln) for ln in body.splitlines() if ln.strip()) if len(v) == len(cols)]
    df = pd.DataFrame(np.array(rows, float) if rows else np.empty((0, len(cols))), columns=cols)
    # A bin-averaged file's pressure and time are means of the scans in each bin, so they move when the scans
    # in a bin change and cannot match rows. Key such a file on the bin itself: decibar bins are centred on
    # multiples of the bin size, time bins start at them.
    btype = re.search(r"#\s*binavg_bintype\s*=\s*(\w+)", head)
    bsize = re.search(r"#\s*binavg_binsize\s*=\s*([0-9.]+)", head)
    if btype and bsize and float(bsize.group(1)) > 0:
        size, low = float(bsize.group(1)), {c.lower(): c for c in df.columns}
        if btype.group(1).lower().startswith("decibar") and "prdm" in low:
            df.insert(0, "_bin", np.round(df[low["prdm"]] / size).astype("int64"))
        elif btype.group(1).lower().startswith("meter") and "depsm" in low:
            df.insert(0, "_bin", np.round(df[low["depsm"]] / size).astype("int64"))
        elif btype.group(1).lower().startswith("second") and "times" in low:
            df.insert(0, "_bin", np.floor(df[low["times"]] / size).astype("int64"))
    return df


def read_any(path: Path) -> pd.DataFrame:
    if path.suffix.lower() == ".cnv":
        return read_cnv(path)
    return pd.read_csv(path, encoding="utf-8-sig", low_memory=False)


def pick_key(df: pd.DataFrame, suffix: str) -> list[str]:
    low = {c.lower(): c for c in df.columns}
    if suffix == ".cnv":
        options = [["_bin"], ["scan"], ["times"], ["timej"], ["prdm"], ["prm"], ["prsm"]]
    else:
        t = next((low[k] for k in ("time_utc", "datetime_utc", "time", "timej") if k in low), None)
        p = next((low[k] for k in ("pressure_db", "pressure_dbar", "prdm", "pres", "depth_m") if k in low), None)
        c = next((low[k] for k in ("cast", "cast_id") if k in low), None)
        f = low.get("suna_file")
        options = [[t] if t else None, [t, f] if t and f else None, [t, c] if t and c else None,
                   [p] if p else None, [c, p] if c and p else None]
        options = [[low[x.lower()] if x.lower() in low else x for x in o] for o in options if o]
        return next((o for o in options if not df.duplicated(o).any()), [])
    for o in options:
        if all(k in low for k in o):
            key = [low[k] for k in o]
            if not df.duplicated(key).any():
                return key
    return []


def keyed(df: pd.DataFrame, key: list[str]) -> pd.DataFrame:
    if not key:
        return df.assign(_row=np.arange(len(df))).set_index("_row")
    out = df.copy()
    for k in key:                                            # round float keys so 1.0 and 1.0000001 meet
        if pd.api.types.is_float_dtype(out[k]):
            out[k] = out[k].round(6)
    return out.set_index(key)


def span(idx) -> str:
    if len(idx) == 0:
        return ""
    v = idx.get_level_values(0) if isinstance(idx, pd.MultiIndex) else idx
    try:
        a = pd.to_numeric(pd.Series(v), errors="raise")
        return f"{a.min():g} to {a.max():g}"
    except (ValueError, TypeError):
        s = sorted(map(str, v))
        return f"{s[0]} to {s[-1]}"


def compare(before: Path, after: Path) -> dict:
    a, b = read_any(before), read_any(after)
    key = pick_key(a, before.suffix.lower())
    if key and not all(k in b.columns for k in key):
        key = []
    if key and b.duplicated(key).any():
        key = []
    A, B = keyed(a, key), keyed(b, key)
    only_a, only_b = A.index.difference(B.index), B.index.difference(A.index)
    both = A.index.intersection(B.index)
    moved = []
    for c in [c for c in A.columns if c in B.columns]:
        x, y = A.loc[both, c], B.loc[both, c]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            xv, yv = x.to_numpy(float), y.to_numpy(float)
            nan_x, nan_y = np.isnan(xv), np.isnan(yv)
            bad = (nan_x != nan_y) | (~nan_x & ~nan_y & ~np.isclose(xv, yv, rtol=RTOL, atol=ATOL))
            if bad.any():
                d = np.abs(xv - yv)[~nan_x & ~nan_y & bad]
                moved.append((c, int(bad.sum()), float(d.max()) if d.size else np.nan, span(both[bad])))
        else:
            # Text, flags and mixed columns. An empty cell on both sides is equal. pandas 3 keeps empty cells
            # as NaN through astype(str), and NaN != NaN, so a plain string comparison counted every
            # empty cell as moved, even between identical files.
            mx, my = x.isna().to_numpy(), y.isna().to_numpy()
            xs = np.array([str(v) for v in x.tolist()], dtype=object)
            ys = np.array([str(v) for v in y.tolist()], dtype=object)
            bad = (mx != my) | (~mx & ~my & (xs != ys))
            if bad.any():
                moved.append((c, int(bad.sum()), np.nan, span(both[bad])))
    return dict(key="+".join(key) if key else "row order", n_before=len(a), n_after=len(b),
                removed=len(only_a), added=len(only_b), added_span=span(only_b), removed_span=span(only_a),
                moved=moved, new_cols=[c for c in b.columns if c not in a.columns],
                gone_cols=[c for c in a.columns if c not in b.columns])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("before"); ap.add_argument("after")
    ap.add_argument("--detail", action="store_true", help="print every file, not only those that changed")
    ap.add_argument("--csv", help="write the per-file table here")
    a = ap.parse_args()
    B0, B1 = Path(a.before), Path(a.after)
    files = sorted(p for lv in LEVELS for p in (B0 / lv).rglob("*") if p.suffix.lower() in (".csv", ".cnv"))
    if not files:
        print(f"no .csv or .cnv under {B0}\\L1, L2 or L3"); return 1
    rows, by_folder = [], defaultdict(lambda: dict(files=0, missing=0, added=0, removed=0, changed=0, cols=0))
    for f in files:
        rel = f.relative_to(B0)
        g = by_folder[rel.parent.as_posix()]
        g["files"] += 1
        tgt = B1 / rel
        if not tgt.exists():
            g["missing"] += 1; rows.append(dict(file=rel.as_posix(), note="missing after")); continue
        try:
            r = compare(f, tgt)
        except Exception as e:                               # a readable table with header lines, a figure CSV...
            rows.append(dict(file=rel.as_posix(), note=f"not compared: {type(e).__name__}: {str(e)[:80]}"))
            print(f"{rel.as_posix()}  not compared ({type(e).__name__}: {str(e)[:80]})"); continue
        g["added"] += r["added"]; g["removed"] += r["removed"]
        g["changed"] += bool(r["moved"]); g["cols"] += bool(r["new_cols"] or r["gone_cols"])
        rows.append(dict(file=rel.as_posix(), key=r["key"], before=r["n_before"], after=r["n_after"],
                         added=r["added"], added_span=r["added_span"], removed=r["removed"],
                         moved="; ".join(f"{c} x{n} (max {d:.3g}; {s})" for c, n, d, s in r["moved"]),
                         new_cols=",".join(r["new_cols"]), gone_cols=",".join(r["gone_cols"])))
        if a.detail or r["added"] or r["removed"] or r["moved"] or r["new_cols"] or r["gone_cols"]:
            print(f"{rel.as_posix()}  [{r['key']}]  rows {r['n_before']} -> {r['n_after']}"
                  f"  added {r['added']}{' (' + r['added_span'] + ')' if r['added'] else ''}"
                  f"  removed {r['removed']}{' (' + r['removed_span'] + ')' if r['removed'] else ''}")
            for c, n, d, s in r["moved"]:
                print(f"    moved: {c}: {n} rows, max |change| {d:.4g}, at {s}")
            if r["new_cols"] or r["gone_cols"]:
                print(f"    columns: new {r['new_cols']}, gone {r['gone_cols']}")
    new_files = sorted(p.relative_to(B1).as_posix() for lv in LEVELS for p in (B1 / lv).rglob("*")
                       if p.suffix.lower() in (".csv", ".cnv") and not (B0 / p.relative_to(B1)).exists())
    print("\nSUMMARY by folder (files; missing after; rows added; rows removed; files with moved values; column changes)")
    for k, g in sorted(by_folder.items()):
        print(f"  {k:40s} {g['files']:4d} {g['missing']:4d} {g['added']:8d} {g['removed']:8d} {g['changed']:5d} {g['cols']:5d}")
    if new_files:
        print(f"  files only after: {len(new_files)} (first: {new_files[0]})")
    if a.csv:
        pd.DataFrame(rows).to_csv(a.csv, index=False, encoding="utf-8-sig")
    return 0


if __name__ == "__main__":
    sys.exit(main())
