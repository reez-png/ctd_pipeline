"""A cruise's L3 profiles as files to deposit: CF netCDF and CSV with IODE quality flags (suncat.export).

Reads `L3/gridded/` (step08), the cast positions (`metadata/stations.csv` or the cast summary), the SUNA calibration
record and, if present, `metadata/dataset_attributes.json` (title, summary, platform, creators, licence: copy
`cruises/_TEMPLATE/metadata/dataset_attributes_TEMPLATE.json`). Writes into `L3/export/` (git-ignored):
`<cruise>_profiles.nc`, `<cruise>_profiles.csv`, `<cruise>_variables.csv`, and prints how many values carry each flag.
Nothing here decides whether the data may be published: that is agreed before anything is deposited.

    python tools/export_dataset.py P45_07
    python tools/export_dataset.py P45_07 --out D:\\deposit\\P45_07
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "src")]
import project_paths as pp  # noqa: E402
from suncat import __version__  # noqa: E402
from suncat import export as ex  # noqa: E402
from suncat.casts import read_cast_positions  # noqa: E402


def git_commit() -> str:
    try:
        r = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                           timeout=10)
        return r.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cruise")
    ap.add_argument("--out", help="folder for the files (default: the cruise's L3/export)")
    a = ap.parse_args(argv)

    cdir = pp.cruise_dir(a.cruise)
    meta = cdir / "metadata"
    gridded = pp.product_dir(a.cruise, "grid_1m_down")
    casts = [f.name[: -len("_L3_1m_down.csv")] for f in sorted(gridded.glob("*_L3_1m_down.csv"))]
    positions = read_cast_positions(meta, a.cruise, casts)
    try:
        from suncat.suna_cal import load_suna_calibration
        cal = load_suna_calibration(cdir)
    except Exception as e:                                   # no record: nitrate counts as not evaluated
        print(f"note: no usable SUNA calibration record ({type(e).__name__}); NTRA is flagged 2 at best")
        cal = None
    exp = ex.build(a.cruise, gridded, positions, ex.stations_from(meta), cal)

    attrs_path = meta / "dataset_attributes.json"
    attrs = json.loads(attrs_path.read_text(encoding="utf-8-sig")) if attrs_path.exists() else {}
    attrs = {k: v for k, v in attrs.items() if not str(k).startswith("_")}
    history = f"SUNCAT {__version__} (git {git_commit()}) tools/export_dataset.py from L3/gridded"
    out = Path(a.out) if a.out else pp.product_dir(a.cruise, "dataset_export", create=True)
    nc = ex.write_netcdf(exp, out / f"{a.cruise}_profiles.nc", attrs, history)
    csv, var = ex.write_csv(exp, out)

    t = exp.table
    print(f"===== {a.cruise}: {t['cast_id'].nunique()} casts, {len(t)} bins, {t['PRES'].min():g} to "
          f"{t['PRES'].max():g} dbar")
    with pd.option_context("display.width", 160):
        print(ex.flag_summary(t).to_string())
    for n in exp.notes:
        print(f"note: {n}")
    miss = ex.missing_attrs(attrs)
    if miss:
        print(f"note: dataset attributes still to fill ({attrs_path.name}): {', '.join(miss)}")
    print(f"wrote {nc}\n      {csv}\n      {var}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
