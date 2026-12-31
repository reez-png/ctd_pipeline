"""Down-cast against up-cast salinity in the real products and in a sandbox reprocess, cast by cast. Reads only.

Reads each cast's 1 s file (product ctd_1s; it keeps the scans Loop Edit marked bad) from the real cruise folder
and from the sandbox (default C:\\AgentScratch\\reprocess_<cruise>\\repo), and compares the legs as
suncat.qc.downup describes: salinity at the same temperature, down minus up, in the thermocline. With too little
thermal-mass correction (or too much temperature advance) the thermocline value is positive, with too much
negative; the better setting leaves the smaller difference. The paired test compares each cast's thermocline
|down - up| between the two (Wilcoxon signed rank). A pressure-space column is printed too; internal waves between
the legs make it noisier.

    python tools/ctm_downup.py                  # P45_06, P45_07 and P45_08
    python tools/ctm_downup.py P45_07 --casts
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "src")]
import project_paths as pp  # noqa: E402
from suncat.io.cnv import read_cnv_fields  # noqa: E402
from suncat.qc.downup import GRID_C, downup_metrics  # noqa: E402
from suncat.sbe.emulate import is_bad  # noqa: E402

SANDBOX = r"C:\AgentScratch\reprocess_{cruise}\repo"
CRUISES = ["P45_06", "P45_07", "P45_08"]


def folders(cruise: str, key: str, sandbox: str) -> tuple[Path, Path]:
    real = pp.product_dir(cruise, key)
    return real, Path(sandbox.format(cruise=cruise)) / real.relative_to(pp.project_root())


def cast_metrics(path: Path) -> dict:
    df = read_cnv_fields(path)
    low = {c.lower(): c for c in df.columns}
    first = lambda *ks: next((df[low[k]].to_numpy(float) for k in ks if k in low), None)
    v = dict(t=first("times"), p=first("prdm", "prsm", "prm"), T=first("tv290c", "t090c", "t090"), S=first("sal00"))
    if any(x is None for x in v.values()):
        raise ValueError(f"{path.name}: needs timeS, pressure, temperature and sal00; the file has {list(df.columns)}")
    good = ~is_bad(v["S"]) & ~is_bad(v["T"]) & ~is_bad(v["p"]) & (v["S"] > 0)
    return downup_metrics(*(x[good] for x in v.values()))


def cruise_report(cruise: str, sandbox: str, per_cast: bool) -> None:
    from scipy.stats import wilcoxon

    real, sand = folders(cruise, "ctd_1s", sandbox)
    if not sand.exists():
        print(f"===== {cruise}: no sandbox folder {sand}"); return
    rows = []
    for f in sorted(real.glob("*.cnv")):
        g = sand / f.name
        if g.exists():
            old, new = cast_metrics(f), cast_metrics(g)
            rows.append({"cast": f.stem, **{f"old_{k}": x for k, x in old.items()}, **{f"new_{k}": x for k, x in new.items()}})
    if not rows:
        print(f"===== {cruise}: no paired 1 s files"); return
    r = pd.DataFrame(rows)
    use = r.dropna(subset=["old_th_abs", "new_th_abs"])
    print(f"===== {cruise}: {len(r)} casts paired, {len(use)} with a thermocline on both legs"
          f" (median {use.new_n_th.median():.0f} thermocline grid points of {GRID_C} degC per cast)")
    print("  down minus up salinity at the same temperature (PSU); median over casts")
    print("                       thermocline signed   thermocline |dS|   all signed   all |dS|   pressure-space |dS|")
    for k, label in (("old", "real products"), ("new", "sandbox")):
        print(f"    {label:16s}  {use[f'{k}_th_signed'].median():+18.4f} {use[f'{k}_th_abs'].median():18.4f}"
              f" {use[f'{k}_all_signed'].median():+12.4f} {use[f'{k}_all_abs'].median():10.4f}"
              f" {use[f'{k}_p_abs'].median():20.4f}")
    diff = use.new_th_abs - use.old_th_abs
    line = (f"  thermocline |dS| smaller in the sandbox in {int((diff < 0).sum())} of {len(use)} casts;"
            f" median change {diff.median():+.4f} PSU")
    if len(use) >= 6 and (diff != 0).any():
        line += f"; Wilcoxon signed rank p = {wilcoxon(use.new_th_abs, use.old_th_abs).pvalue:.3g}"
    print(line)
    print(f"  thermocline signed dS positive in {(use.old_th_signed > 0).sum()} casts (real) and "
          f"{(use.new_th_signed > 0).sum()} (sandbox)")
    if per_cast:
        print("  per cast (thermocline, PSU): real signed, sandbox signed | real |dS|, sandbox |dS| | grid points")
        for _, x in r.iterrows():
            print(f"    {x.cast:20s} {x.old_th_signed:+.4f} {x.new_th_signed:+.4f} | {x.old_th_abs:.4f} {x.new_th_abs:.4f}"
                  f" | {x.new_n_th:.0f}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cruises", nargs="*", default=CRUISES)
    ap.add_argument("--casts", action="store_true", help="also print a line per cast")
    ap.add_argument("--sandbox", default=SANDBOX, help="sandbox repository, {cruise} filled in (default %(default)s)")
    a = ap.parse_args()
    for c in a.cruises:
        cruise_report(c, a.sandbox, a.casts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
