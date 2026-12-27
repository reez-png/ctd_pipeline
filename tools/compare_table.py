"""Two versions of one table, cell by cell: which rows, which columns, the value before and after.

    python tools/compare_table.py BEFORE.csv AFTER.csv
    python tools/compare_table.py BEFORE.csv AFTER.csv --key cast --cols tau_s,L_m
    python tools/compare_table.py --panel P45_06 lag_diagnosis     # the panel's last copy against the current file

tools/compare_products.py says how many values moved in each column; this says which and to what, for reading what
a rerun actually changed (for example a diagnosis table after its inputs were rerun). Rows are matched on --key, or
on the key compare_products would choose, or on a cast column when that is unique, or else on row order (said so).
Numbers count as equal within compare_products' tolerance. Reads only.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "tools"), str(REPO / "src"), str(REPO)]
import compare_products as cp  # noqa: E402


def choose_key(a: pd.DataFrame, b: pd.DataFrame, suffix: str, key: list[str] | None) -> list[str]:
    if key:
        return key
    k = cp.pick_key(a, suffix)
    if k and all(c in b.columns for c in k) and not b.duplicated(k).any():
        return k
    for c in ("cast", "cast_id", "station"):
        if c in a.columns and c in b.columns and not a[c].duplicated().any() and not b[c].duplicated().any():
            return [c]
    return []


def _same(x, y) -> bool:
    if pd.isna(x) and pd.isna(y):
        return True
    if pd.isna(x) or pd.isna(y):
        return False
    try:
        return bool(np.isclose(float(x), float(y), rtol=cp.RTOL, atol=cp.ATOL))
    except (TypeError, ValueError):
        return str(x) == str(y)


def changed_cells(before: Path, after: Path, key: list[str] | None = None, cols: list[str] | None = None):
    """(key used, rows only before, rows only after, [(row, column, before, after)])."""
    a, b = cp.read_any(before), cp.read_any(after)
    k = choose_key(a, b, before.suffix.lower(), key)
    A, B = cp.keyed(a, k), cp.keyed(b, k)
    both = A.index.intersection(B.index)
    columns = [c for c in A.columns if c in B.columns and (not cols or c in cols)]
    cells = []
    for row in both:
        for c in columns:
            x, y = A.at[row, c], B.at[row, c]
            if not _same(x, y):
                cells.append((row, c, x, y))
    return ("+".join(k) if k else "row order", list(A.index.difference(B.index)),
            list(B.index.difference(A.index)), cells)


def _fmt(v) -> str:
    if isinstance(v, float):
        return "" if np.isnan(v) else f"{v:.6g}"
    return str(v)


def report(before: Path, after: Path, key=None, cols=None, limit: int = 200) -> str:
    k, gone, new, cells = changed_cells(before, after, key, cols)
    out = [f"{after.name}: rows matched on {k}; {len(cells)} cell(s) differ"
           + (f"; {len(gone)} row(s) only before" if gone else "") + (f"; {len(new)} row(s) only after" if new else "")]
    if cells:
        w = max(len(str(r)) for r, *_ in cells[:limit])
        wc = max(len(str(c)) for _, c, *_ in cells[:limit])
        out.append(f"  {'row':<{w}}  {'column':<{wc}}  before -> after (change)")
        for r, c, x, y in cells[:limit]:
            try:
                diff = float(y) - float(x)
                d = "" if np.isnan(diff) else f"  ({diff:+.4g})"      # empty before or after: no change to show
            except (TypeError, ValueError):
                d = ""
            out.append(f"  {str(r):<{w}}  {c:<{wc}}  {_fmt(x)} -> {_fmt(y)}{d}")
        if len(cells) > limit:
            out.append(f"  ... and {len(cells) - limit} more")
    for label, rows in (("only before", gone), ("only after", new)):
        if rows:
            out.append(f"  rows {label}: " + ", ".join(map(str, rows[:20])) + (" ..." if len(rows) > 20 else ""))
    return "\n".join(out)


def panel_pair(cruise: str, step_id: str) -> list[tuple[Path, Path]]:
    """The newest panel copy of a step's outputs and the current files, for each table in it."""
    import project_paths as pp
    from suncat import panel
    cdir = pp.cruise_dir(cruise)
    runs = sorted(d for d in (cdir / panel.SNAPSHOTS).glob(f"{step_id}_2*") if any(
        p.is_file() and not p.name.startswith("_panel_") for p in d.rglob("*")))
    if not runs:
        raise SystemExit(f"no panel copy for {step_id} in {cdir / panel.SNAPSHOTS}")
    print(f"before: {runs[-1].name}")
    return [(p, cdir / p.relative_to(runs[-1])) for p in sorted(runs[-1].rglob("*"))
            if p.is_file() and not p.name.startswith("_panel_") and p.suffix.lower() in (".csv", ".cnv")]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("files", nargs="*", help="BEFORE AFTER")
    ap.add_argument("--panel", nargs=2, metavar=("CRUISE", "STEP"))
    ap.add_argument("--key", help="row key column(s), comma separated")
    ap.add_argument("--cols", help="only these columns, comma separated")
    ap.add_argument("--limit", type=int, default=200)
    a = ap.parse_args(argv)
    key = a.key.split(",") if a.key else None
    cols = a.cols.split(",") if a.cols else None
    pairs = panel_pair(*a.panel) if a.panel else [tuple(map(Path, a.files))] if len(a.files) == 2 else None
    if not pairs:
        ap.error("give BEFORE AFTER, or --panel CRUISE STEP")
    for before, after in pairs:
        if not after.is_file():
            print(f"{after}: no current file (removed since)")
            continue
        print(report(before, after, key, cols, a.limit))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
