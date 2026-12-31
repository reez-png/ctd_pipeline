"""Are the down-cast depths the new Section start regained as good as the rest? Down against up, per cast. Reads only.

    python tools/near_surface_legs_check.py P45_06 P45_07 P45_08

Per cast, from the 1 s CTD file (L1/CTD/CTD_1s; it keeps the scans Loop Edit marked bad, as the SUNA merge needs every second), the record is split at the
deepest scan into down and up legs, each binned to 1 dbar (median), and |down - up| of temperature and salinity is
taken bin by bin in three bands:
    top        0 to 2 dbar                 the wave and bubble zone (the near-surface flag question)
    regained   2 dbar to the old start     kept since the Dec 2026 Section change (old start from
                                           _audit/section_onset_dryrun.csv; 8 dbar if that table is missing)
    reference  the old start to 10 dbar below it, where both rules kept the down-cast
If the regained band agrees about as well as the reference band, those depths are as good as the rest. A cast enters
the paired comparison only if it has at least 2 bins in both bands. Observational: down and up are minutes apart
and the near-surface water changes, so disagreement there is not all sensor error.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import project_paths as pp  # noqa: E402

NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def read_cnv(path: Path) -> pd.DataFrame:
    head, body = path.read_text(encoding="latin-1", errors="replace").split("*END*", 1)
    names = [ln.split("=", 1)[1].split(":")[0].strip() for ln in head.splitlines() if ln.startswith("# name ")]
    bad = re.search(r"#\s*bad_flag\s*=\s*([-+0-9.eE]+)", head)
    rows = [v for v in (NUM.findall(ln) for ln in body.splitlines() if ln.strip()) if len(v) == len(names)]
    df = pd.DataFrame(np.array(rows, float) if rows else np.empty((0, len(names))), columns=names)
    df = df.loc[:, ~df.columns.duplicated()]
    if bad is not None:
        df = df.replace(float(bad.group(1)), np.nan)
    return df


def col(df, *prefixes):
    for p in prefixes:
        hit = [c for c in df.columns if c.lower().startswith(p)]
        if hit:
            return hit[0]
    return None


def legs(df):
    pc, tc, sc = col(df, "prdm", "prm", "prsm", "pres"), col(df, "t090", "t068", "tv290", "t190"), col(df, "sal00", "sal")
    if pc is None or tc is None or sc is None or df[pc].notna().sum() < 10:
        return None
    df = df.dropna(subset=[pc])
    i = int(df[pc].to_numpy().argmax())
    out = {}
    for name, part in (("down", df.iloc[:i + 1]), ("up", df.iloc[i:])):
        b = np.floor(part[pc].to_numpy()).astype(int)
        out[name] = part.assign(bin=b).groupby("bin")[[tc, sc]].median()
    d = out["down"].join(out["up"], lsuffix="_d", rsuffix="_u", how="inner")
    return pd.DataFrame({"T": (d[f"{tc}_d"] - d[f"{tc}_u"]).abs(), "S": (d[f"{sc}_d"] - d[f"{sc}_u"]).abs()})


def sign_p(k, n):
    from math import comb
    if n == 0:
        return np.nan
    tail = sum(comb(n, j) for j in range(0, min(k, n - k) + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cruises", nargs="+")
    a = ap.parse_args()
    for cruise in a.cruises:
        cdir = pp.cruise_dir(cruise)
        dry = cdir / "_audit" / "section_onset_dryrun.csv"
        old = {}
        if dry.exists():
            t = pd.read_csv(dry, encoding="utf-8-sig")
            old = {str(r["cast"]).upper(): float(r["old"]) for _, r in t.iterrows() if pd.notna(r.get("old"))}
        files = sorted(pp.product_dir(cruise, "ctd_1s").glob("*_1s.cnv"))
        print(f"\n{cruise}: |down - up| per 1 dbar bin, median per band (T in degC, S in PSU); old start from "
              f"{'the dry run' if old else '8 dbar (no dry-run table)'}")
        print(f"  {'cast':14s} {'old start':>9s} | {'T top':>7s} {'T regained':>10s} {'T ref':>7s} | "
              f"{'S top':>7s} {'S regained':>10s} {'S ref':>7s} | bins top/reg/ref")
        pairs = []
        for f in files:
            cast = re.sub(r"_1s$", "", f.stem, flags=re.I).upper()
            d = legs(read_cnv(f))
            if d is None:
                print(f"  {cast[-6:]:14s} no pressure, temperature or salinity column"); continue
            o = old.get(cast, 8.0)
            top, reg, ref = d[d.index < 2], d[(d.index >= 2) & (d.index < np.floor(o))], d[(d.index >= np.floor(o)) & (d.index < np.floor(o) + 10)]
            med = lambda x, c: f"{x[c].median():.4f}" if len(x) else "-"
            print(f"  {cast[-6:]:14s} {o:9.1f} | {med(top,'T'):>7s} {med(reg,'T'):>10s} {med(ref,'T'):>7s} | "
                  f"{med(top,'S'):>7s} {med(reg,'S'):>10s} {med(ref,'S'):>7s} | {len(top)}/{len(reg)}/{len(ref)}")
            if len(reg) >= 2 and len(ref) >= 2:
                pairs.append((reg["T"].median(), ref["T"].median(), reg["S"].median(), ref["S"].median()))
        if pairs:
            P = np.array(pairs)
            for j, (name, unit) in enumerate((("temperature", "degC"), ("salinity", "PSU"))):
                rg, rf = P[:, 2 * j], P[:, 2 * j + 1]
                k = int((rg > rf).sum()); n = int((rg != rf).sum())
                print(f"  {name}: casts with both bands {len(P)}; median |down - up| regained {np.median(rg):.4f} vs "
                      f"reference {np.median(rf):.4f} {unit}; regained larger on {k} of {n} casts (exact sign test p = {sign_p(k, n):.3g})")
        else:
            print("  no cast has 2 bins in both the regained and the reference band (rerun step01 first?)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
