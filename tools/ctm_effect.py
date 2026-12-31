"""How far a sandbox reprocess moved salinity, density and temperature in the 1 dbar down-casts, and where in the
water column. Reads only; prints only.

Pairs each real 1 dbar down-cast file (product ctd_grid_1m_down) with the sandbox one (default
C:\\AgentScratch\\reprocess_<cruise>\\repo, as the reprocess job leaves it), matches bins on round(pressure) and
reports dS = sandbox - real (sal00), dsigma (sigma-theta) and the largest temperature change, then dS by the real
file's temperature gradient and by pressure band, and per cast (--casts) the largest change and where it is.

    python tools/ctm_effect.py                         # P45_06, P45_07 and P45_08
    python tools/ctm_effect.py P45_07 --casts
    python tools/ctm_effect.py P45_07 --sandbox D:\\other\\{cruise}\\repo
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
from suncat.sbe.emulate import is_bad  # noqa: E402

SANDBOX = r"C:\AgentScratch\reprocess_{cruise}\repo"
CRUISES = ["P45_06", "P45_07", "P45_08"]
GRAD_CLASSES = [(0, 0.02, "weak   |dT/dp| < 0.02"), (0.02, 0.1, "medium 0.02 to 0.1"), (0.1, np.inf, "strong |dT/dp| > 0.1")]
P_BANDS = [(0, 20), (20, 50), (50, 100), (100, 200), (200, 500), (500, 10000)]


def folders(cruise: str, key: str, sandbox: str) -> tuple[Path, Path]:
    real = pp.product_dir(cruise, key)
    return real, Path(sandbox.format(cruise=cruise)) / real.relative_to(pp.project_root())


def read_bins(path: Path) -> pd.DataFrame:
    df = read_cnv_fields(path)
    low = {c.lower(): c for c in df.columns}
    first = lambda *ks: next((low[k] for k in ks if k in low), None)
    sig = next((c for c in df.columns if c.lower().startswith("sigma-")), None)
    # The 19plus V2 writes strain-gauge pressure and tv290C; other Sea-Bird CTDs write prDM and t090C.
    need = {"p": first("prdm", "prsm", "prm"), "t": first("tv290c", "t090c", "t090"), "s": low.get("sal00"), "sig": sig}
    if None in need.values():
        raise ValueError(f"{path.name}: no column for {[k for k, v in need.items() if v is None]}; "
                         f"the file has {list(df.columns)}")
    out = df[list(need.values())].copy()
    out.columns = list(need)
    out = out[~is_bad(out.s) & ~is_bad(out.t)]
    out["bin"] = out.p.round().astype("int64")
    return out.drop_duplicates("bin").set_index("bin").sort_index()


def stats(x: pd.Series) -> str:
    a = x.abs()
    return (f"n {len(x):5d}  median |d| {a.median():.4f}  95th {a.quantile(.95):.4f}  max {a.max():.4f}"
            f"  mean signed {x.mean():+.4f}  share negative {(x < 0).mean():.0%}")


def cruise_report(cruise: str, sandbox: str, per_cast: bool) -> None:
    real, sand = folders(cruise, "ctd_grid_1m_down", sandbox)
    if not sand.exists():
        print(f"===== {cruise}: no sandbox folder {sand}"); return
    frames = []
    for f in sorted(real.glob("*.cnv")):
        g = sand / f.name
        if not g.exists():
            continue
        a, b = read_bins(f), read_bins(g)
        both = a.index.intersection(b.index)
        a, b = a.loc[both], b.loc[both]
        d = pd.DataFrame({"cast": f.stem, "p": a.p, "dS": b.s - a.s, "dsig": b.sig - a.sig, "dT": b.t - a.t})
        d["grad"] = np.gradient(a.t.to_numpy(), a.p.to_numpy()) if len(a) > 2 else np.nan
        frames.append(d)
    if not frames:
        print(f"===== {cruise}: no paired files"); return
    d = pd.concat(frames)
    print(f"===== {cruise}: {d.cast.nunique()} casts, {len(d)} one-dbar bins")
    print(f"  temperature moved at most {d.dT.abs().max():.5f} degC (median |d| {d.dT.abs().median():.5f};"
          f" 0 unless the temperature alignment changed)")
    print(f"  salinity  {stats(d.dS)}")
    print(f"  sigma     {stats(d.dsig)}")
    print("  salinity by temperature gradient (degC per dbar, real file):")
    for lo, hi, name in GRAD_CLASSES:
        s = d[(d.grad.abs() >= lo) & (d.grad.abs() < hi)]
        if len(s):
            print(f"    {name:24s} {stats(s.dS)}")
    print("  salinity by pressure band (dbar):")
    for lo, hi in P_BANDS:
        s = d[(d.p >= lo) & (d.p < hi)]
        if len(s):
            print(f"    {lo:4d} to {hi:<5d}             {stats(s.dS)}")
    r = d[["dS", "grad"]].dropna()
    print(f"  Spearman rank correlation of |dS| with |dT/dp|: {r.dS.abs().corr(r.grad.abs(), method='spearman'):.2f}"
          f" (n {len(r)})")
    s = r[(r.grad.abs() >= 0.1) & (r.dS.abs() > 1e-4)]
    if len(s):
        print(f"  strong-gradient bins with |dS| > 0.0001: {len(s)}; dS has the sign of dT/dp in "
              f"{(np.sign(s.dS) == np.sign(s.grad)).mean():.0%}")
    if per_cast:
        print("  per cast: max |dS|, at pressure, dT/dp there, median |dS|, max |dT|")
        for cast, c in d.groupby("cast"):
            row = c.loc[c.dS.abs().idxmax()]
            print(f"    {cast:22s} {c.dS.abs().max():.4f} at {row.p:7.1f} dbar  dT/dp {row.grad:+.3f}"
                  f"  median {c.dS.abs().median():.4f}  max |dT| {c.dT.abs().max():.4f}")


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
