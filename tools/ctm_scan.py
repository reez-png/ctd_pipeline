"""Scan the temperature advance (Align CTD) and Cell Thermal Mass together, scored by down-cast against up-cast
salinity. Reads only; writes two CSVs outside the repository.

From each cast's Filter-stage file (4 Hz, before alignment) it applies Align CTD and Cell Thermal Mass in Python
(suncat.sbe.emulate), computes PSS-78 salinity, keeps the scans Section kept that Loop Edit did not mark bad
(--scans all keeps those too, as the 1 s product does), averages them into 1 s bins and scores the cast as
suncat.qc.downup describes: down minus up salinity at the same temperature, in the thermocline. A setting's score
is the median over casts. Temperature alignment and thermal mass trade off against each other, so expect a band of
good settings rather than a sharp optimum; the bootstrap (casts resampled) shows how firmly the data pin it down.

1. Validation first, per cruise: the Python steps must reproduce Sea-Bird's own files, at the settings written in
   their headers (else --products-setting / --sandbox-setting): aligned temperature against Align_CTD,
   conductivity against Cell_tm (real products, and the last sandbox reprocess if there is one), and PSS-78
   salinity against Derived sal00 below 3 dbar. If temperature or conductivity is not reproduced the scan stops
   (--force goes on). The last scans of a record, after the cast and out of the water, are left out: Align has no
   temperature to give them.
2. The scan: by default advance 0.2 to 1.0 s by 0.1, alpha 0 to 0.06 by 0.01, 1/beta 4 to 12 s; --fine is
   advance 0.45 to 0.75 by 0.025, alpha 0 to 0.05 by 0.005, 1/beta 2 to 12 by 1.

    python tools/ctm_scan.py                        # P45_06, P45_07 and P45_08
    python tools/ctm_scan.py P45_09 --fine
    python tools/ctm_scan.py --validate-only        # after a sandbox reprocess

docs/VALIDATION.md, "Temperature alignment and Cell Thermal Mass", has the Dec 2026 result.
"""
from __future__ import annotations

import argparse
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "src")]
import project_paths as pp  # noqa: E402
from suncat.calc.salinity import practical_salinity  # noqa: E402
from suncat.io.cnv import read_cnv_fields  # noqa: E402
from suncat.qc.downup import SURFACE_DBAR, bin_seconds, downup_metrics  # noqa: E402
from suncat.sbe.emulate import align, cell_thermal_mass, is_bad  # noqa: E402

SANDBOX = r"C:\AgentScratch\reprocess_{cruise}\repo"
CRUISES = ["P45_06", "P45_07", "P45_08"]
PRES, TEMP, COND = ("prdm", "prsm", "prm"), ("tv290c", "t090c", "t090"), ("c0s/m",)
C_TOL_999, C_TOL_MAX = 3e-6, 2e-5          # S/m; the files print 6 decimals
T_TOL_999, T_TOL_MAX = 2e-4, 2e-3          # degC; 4 decimals
S_TOL_999, S_TOL_MAX = 1e-3, 5e-3          # PSU


# ---------------------------------------------------------------- reading
def folders(cruise: str, key: str, sandbox: str) -> tuple[Path, Path]:
    real = pp.product_dir(cruise, key)
    return real, Path(sandbox.format(cruise=cruise)) / real.relative_to(pp.project_root())


def stage_files(folder: Path) -> dict[str, Path]:
    out = {}
    for f in sorted(folder.glob("*.cnv")) if folder.is_dir() else []:
        m = re.match(r"(.*_CTD_\d+)", f.stem)
        if m:
            out[m.group(1)] = f
    return out


def column(df: pd.DataFrame, names, path: Path) -> np.ndarray:
    low = {c.lower(): c for c in df.columns}
    c = next((low[n] for n in names if n in low), None)
    if c is None:
        raise ValueError(f"{path.name}: no column among {names}; the file has {list(df.columns)}")
    return df[c].to_numpy(float)


def time_of(df: pd.DataFrame, path: Path, dt: float) -> np.ndarray:
    """Elapsed seconds: timeS, else the scan count times the interval (every stage comes from the same DatCnv)."""
    low = {c.lower(): c for c in df.columns}
    if "times" in low:
        return df[low["times"]].to_numpy(float)
    if "scan" in low:
        return (df[low["scan"]].to_numpy(float) - 1) * dt
    raise ValueError(f"{path.name}: no timeS or scan column; the file has {list(df.columns)}")


def keys(t: np.ndarray, dt: float) -> pd.Index:
    return pd.Index(np.round(t / dt).astype("int64"))


def header_settings(path: Path) -> dict:
    """The Align CTD temperature advance and Cell Thermal Mass settings Sea-Bird wrote into a file's header."""
    head = path.read_text(encoding="latin-1", errors="replace").split("*END*", 1)[0]
    out = {}
    m = re.search(r"#\s*alignctd_adv\s*=\s*(.*)", head)
    if m:
        t = re.search(r"\b(?:tv290C|t090C|t090)\s+([-+0-9.]+)", m.group(1))
        out["adv"] = float(t.group(1)) if t else 0.0          # temperature not listed: not advanced
    m = re.search(r"#\s*celltm_alpha\s*=\s*([-+0-9.eE]+)", head)
    if m:
        out["alpha"] = float(m.group(1))
    m = re.search(r"#\s*celltm_tau\s*=\s*([-+0-9.eE]+)", head)
    if m:
        out["inv_beta"] = float(m.group(1))
    return out


class Cast:
    def __init__(self, name: str, f_filter: Path, f_loop: Path):
        df = read_cnv_fields(f_filter)
        dt = df.attrs.get("interval_value")
        if not (dt and np.isfinite(dt) and dt > 0):
            raise ValueError(f"{f_filter.name}: no '# interval = seconds:' line")
        self.name, self.dt = name, float(dt)
        self.t = time_of(df, f_filter, self.dt)
        self.p = column(df, PRES, f_filter)
        self.T = column(df, TEMP, f_filter)
        self.C = column(df, COND, f_filter)
        self.key = keys(self.t, self.dt)
        lp = read_cnv_fields(f_loop)
        low = {c.lower(): c for c in lp.columns}
        flag = lp[low["flag"]].to_numpy(float) if "flag" in low else np.zeros(len(lp))
        idx = self.key.get_indexer(keys(time_of(lp, f_loop, self.dt), self.dt))
        ok = idx >= 0
        self.window = idx[ok]                                   # scans Section kept
        self.good = idx[ok & (flag == 0)]                       # and Loop Edit did not mark bad
        self._al: dict[float, np.ndarray] = {}

    def aligned(self, adv: float) -> np.ndarray:
        if adv not in self._al:
            self._al[adv] = align(self.t, self.T, adv)
        return self._al[adv]


def evaluate(c: Cast, adv: float, alpha: float, inv_beta: float, scans: str = "good") -> dict:
    T = c.aligned(adv)
    C = cell_thermal_mass(c.C, T, c.dt, alpha, inv_beta)
    sel = c.good if scans == "good" else c.window
    sel = sel[np.isfinite(T[sel])]
    S = practical_salinity(C[sel], T[sel], c.p[sel])
    return downup_metrics(*bin_seconds(c.t[sel], c.p[sel], T[sel], S))


# ---------------------------------------------------------------- validation
def compare_on_keys(c: Cast, mine: np.ndarray, path: Path, cols, extra_ok=None) -> np.ndarray:
    """mine minus the file's column on the scans Section kept, leaving out bad values and the scans after the
    last aligned temperature (out of the water at the end of the record)."""
    df = read_cnv_fields(path)
    v = column(df, cols, path)
    idx = c.key.get_indexer(keys(time_of(df, path, c.dt), c.dt))
    inwin = np.zeros(len(c.t), bool)
    inwin[c.window] = True
    ok = (idx >= 0) & ~is_bad(v)
    ok[ok] = inwin[idx[ok]] & np.isfinite(mine[idx[ok]])
    if extra_ok is not None:
        ok[ok] = extra_ok[idx[ok]]
    return mine[idx[ok]] - v[ok]


def line(label, parts, unit, tol) -> bool:
    if not parts:
        print(f"    {label:48s} no files to compare"); return True
    a = np.abs(np.concatenate(parts))
    if not a.size:
        print(f"    {label:48s} no shared scans"); return True
    q, mx = np.quantile(a, 0.999), a.max()
    ok = q <= tol[0] and mx <= tol[1]
    print(f"    {label:48s} n {len(a):7d}  99.9th {q:.2e}  max {mx:.2e} {unit}  {'ok' if ok else 'NOT REPRODUCED'}")
    return ok


def validate(cruise: str, casts: list[Cast], sandbox: str, products_setting, sandbox_setting) -> bool:
    ok = True
    print(f"  validation, {len(casts)} casts")
    for label, root_kind, fallback in (("real", "real", products_setting), ("sandbox", "sand", sandbox_setting)):
        al_dir, sb_al = folders(cruise, "ctd_align", sandbox)
        ctm_dir, sb_ctm = folders(cruise, "ctd_celltm", sandbox)
        al = stage_files(al_dir if root_kind == "real" else sb_al)
        ctm = stage_files(ctm_dir if root_kind == "real" else sb_ctm)
        if not al and not ctm:
            print(f"    {label}: no Align_CTD or Cell_tm files"); continue
        first = next(iter(ctm.values()), None) or next(iter(al.values()))
        h = header_settings(first)
        st = (h.get("adv", fallback[0]), h.get("alpha", fallback[1]), h.get("inv_beta", fallback[2]))
        src = "file headers" if {"adv", "alpha", "inv_beta"} <= set(h) else "partly from the command line"
        print(f"    {label}: advance {st[0]:g} s, alpha {st[1]:g}, 1/beta {st[2]:g} ({src})")
        dT, dC = [], []
        for c in casts:
            T = c.aligned(st[0])
            if c.name in al:
                dT.append(compare_on_keys(c, T, al[c.name], TEMP))
            if c.name in ctm:
                dC.append(compare_on_keys(c, cell_thermal_mass(c.C, T, c.dt, st[1], st[2]), ctm[c.name], COND))
        ok &= line(f"{label}: aligned T vs Align_CTD", dT, "degC", (T_TOL_999, T_TOL_MAX))
        ok &= line(f"{label}: corrected C vs Cell_tm", dC, "S/m", (C_TOL_999, C_TOL_MAX))
        if label == "real":
            der = stage_files(pp.product_dir(cruise, "ctd_derived"))
            dS = []
            for c in casts:
                if c.name in der and c.name in ctm:
                    cdf = read_cnv_fields(ctm[c.name])
                    full = np.full(len(c.t), np.nan)
                    idx = c.key.get_indexer(keys(time_of(cdf, ctm[c.name], c.dt), c.dt))
                    full[idx[idx >= 0]] = column(cdf, COND, ctm[c.name])[idx >= 0]
                    S = practical_salinity(full, c.aligned(st[0]), c.p)
                    dS.append(compare_on_keys(c, S, der[c.name], ("sal00",), extra_ok=(c.p > SURFACE_DBAR) & (full > 1.0)))
            line(f"PSS-78 salinity vs Derived sal00, p > {SURFACE_DBAR:g} dbar", dS, "PSU", (S_TOL_999, S_TOL_MAX))
        v = [evaluate(c, *st, scans="all")["th_signed"] for c in casts]
        print(f"    {label}: thermocline down-up median, all scans {np.nanmedian(v):+.4f} (ctm_downup reads the 1 s files)")
    return ok


# ---------------------------------------------------------------- bootstrap
def bootstrap(r: pd.DataFrame, n: int, seed: int = 1) -> None:
    """Resample the casts with replacement and find the best setting each time."""
    r = r.assign(ib=r.inv_beta.fillna(0.0), cid=r.cruise + "/" + r.cast)
    m = r.pivot_table(index=["adv", "alpha", "ib"], columns="cid", values="abs", aggfunc="first")
    combos, M = m.index.to_frame(index=False), m.to_numpy()
    rng = np.random.default_rng(seed)
    best = np.empty(n, int)
    for i in range(n):
        best[i] = np.nanargmin(np.nanmedian(M[:, rng.integers(0, M.shape[1], M.shape[1])], axis=1))
    b = combos.iloc[best].reset_index(drop=True)
    prod = np.where(b.alpha > 0, b.alpha * b.ib, 0.0)
    q = lambda v: f"{np.percentile(v, 5):g} to {np.percentile(v, 95):g} (median {np.median(v):g})"
    print(f"\n  bootstrap, {n} resamples of the {M.shape[1]} casts: where the best setting falls (5th to 95th percentile)")
    print(f"    T advance {q(b.adv)} s")
    print(f"    alpha     {q(b.alpha)}")
    nz = b.ib[b.alpha > 0]
    if len(nz):
        print(f"    1/beta    {q(nz)} s  (when alpha > 0)")
    print(f"    alpha x 1/beta {q(prod)} s")
    k = b.adv.map("{:.3f}".format) + " / " + b.alpha.map("{:.3f}".format) + " / " + b.ib.map("{:g}".format)
    print("    most frequent best settings (advance / alpha / 1/beta): " +
          ", ".join(f"{s} {v / n:.0%}" for s, v in k.value_counts().head(5).items()))


# ---------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cruises", nargs="*", default=CRUISES)
    ap.add_argument("--scans", choices=["good", "all"], default="good")
    ap.add_argument("--quick", action="store_true", help="a coarse grid, to try it")
    ap.add_argument("--fine", action="store_true", help="advance 0.45 to 0.75 s by 0.025, alpha 0 to 0.05 by 0.005, "
                    "1/beta 2 to 12 s by 1")
    ap.add_argument("--boot", type=int, default=1000, help="bootstrap resamples of the casts (0: none)")
    ap.add_argument("--sandbox", default=SANDBOX, help="sandbox repository, {cruise} filled in (default %(default)s)")
    ap.add_argument("--products-setting", nargs=3, type=float, metavar=("ADV", "ALPHA", "INV_BETA"),
                    default=[0.575, 0.015, 9.0], help="used where the real files' headers do not say")
    ap.add_argument("--sandbox-setting", nargs=3, type=float, metavar=("ADV", "ALPHA", "INV_BETA"),
                    default=[0.575, 0.015, 9.0], help="used where the sandbox files' headers do not say")
    ap.add_argument("--validate-only", action="store_true", help="stop after the validation")
    ap.add_argument("--force", action="store_true", help="scan even if the validation fails")
    ap.add_argument("--out", default=str(Path.home() / "ctm_scan"), help="folder for the CSVs (default %(default)s)")
    a = ap.parse_args(argv)

    if a.quick:
        advs, alphas, ibetas = [0.3, 0.5, 0.7, 0.9], [0.0, 0.02, 0.04, 0.06], [4.0, 8.0, 12.0]
    elif a.fine:
        advs = [round(x, 3) for x in np.arange(0.45, 0.7501, 0.025)]
        alphas = [round(x, 3) for x in np.arange(0, 0.0501, 0.005)]
        ibetas = [float(x) for x in range(2, 13)]
    else:
        advs = [round(x, 2) for x in np.arange(0.2, 1.01, 0.1)]
        alphas = [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06]
        ibetas = [4.0, 6.0, 7.0, 8.0, 10.0, 12.0]
    refs = {"Sea-Bird default (0.5 s, 0.03 / 7)": (0.5, 0.03, 7.0), "no thermal-mass correction, 0.5 s": (0.5, 0.0, np.nan)}
    combos = [(adv, al, ib) for adv in advs for al in alphas for ib in (ibetas if al else [np.nan])]
    for ref in refs.values():
        if not any(ref[0] == x[0] and ref[1] == x[1] and (ref[2] == x[2] or (np.isnan(ref[2]) and np.isnan(x[2])))
                   for x in combos):
            combos.append(ref)

    all_casts, valid = {}, True
    for cr in a.cruises:
        filt, loop = stage_files(pp.product_dir(cr, "ctd_filter")), stage_files(pp.product_dir(cr, "ctd_loopedit"))
        names = sorted(set(filt) & set(loop))
        print(f"===== {cr}: {len(names)} casts with Filter and Loop_Edit files")
        casts = []
        for n in names:
            try:
                casts.append(Cast(n, filt[n], loop[n]))
            except Exception as e:
                print(f"    {n}: skipped ({e})")
        if not casts:
            continue
        valid &= validate(cr, casts, a.sandbox, a.products_setting, a.sandbox_setting)
        all_casts[cr] = casts
    if a.validate_only:
        return 0 if valid else 1
    if not valid and not a.force:
        print("\nTemperature or conductivity was NOT reproduced, so the scan would not stand for Sea-Bird's "
              "processing. Stopping (--force goes on).")
        return 1
    if not all_casts:
        print("no casts"); return 1

    n = sum(len(v) for v in all_casts.values())
    print(f"\nScanning {len(combos)} settings x {n} casts ({a.scans} scans) ...")
    t0, rows = time.time(), []
    for i, (adv, al, ib) in enumerate(combos):
        for cr, casts in all_casts.items():
            for c in casts:
                m = evaluate(c, adv, al, ib if al else 1.0, a.scans)
                rows.append(dict(cruise=cr, cast=c.name, adv=adv, alpha=al, inv_beta=ib,
                                 signed=m["th_signed"], abs=m["th_abs"], n_th=m["n_th"]))
        if (i + 1) % 100 == 0:
            print(f"    {i + 1} of {len(combos)} settings, {time.time() - t0:.0f} s")
    r = pd.DataFrame(rows)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    r.to_csv(out / "scan_percast.csv", index=False)
    combo = ["adv", "alpha", "inv_beta"]
    ok = r.dropna(subset=["abs"])
    summ = ok.groupby(combo, dropna=False).agg(med_abs=("abs", "median"), med_signed=("signed", "median"),
                                              casts=("abs", "size")).reset_index()
    per = ok.groupby(["cruise"] + combo, dropna=False).agg(med_abs=("abs", "median"),
                                                          med_signed=("signed", "median")).reset_index()
    summ.to_csv(out / "scan_summary.csv", index=False)

    def pick(df, adv, al, ib):
        m = (df.adv == adv) & (df.alpha == al) & ((df.inv_beta == ib) if al else df.inv_beta.isna())
        return df[m].iloc[0] if m.any() else None

    ibs = lambda x: "any" if x.alpha == 0 else f"{x.inv_beta:g}"
    print("\n===== all cruises pooled, thermocline down minus up salinity (PSU), median over casts")
    for label, key in refs.items():
        x = pick(summ, *key)
        if x is not None:
            print(f"  {label:36s} |dS| {x.med_abs:.4f}  signed {x.med_signed:+.4f}")
    best = summ.loc[summ.med_abs.idxmin()]
    print(f"  best: T advance {best.adv:.3f} s, alpha {best.alpha:.3f}, 1/beta {ibs(best)}:"
          f" |dS| {best.med_abs:.4f}  signed {best.med_signed:+.4f}")

    def cast_vals(adv, al, ib):
        m = (r.adv == adv) & (r.alpha == al) & ((r.inv_beta == ib) if al else r.inv_beta.isna())
        return r[m].set_index(["cruise", "cast"])["abs"]
    j = pd.concat([cast_vals(best.adv, best.alpha, best.inv_beta), cast_vals(0.5, 0.03, 7.0)], axis=1,
                  keys=["best", "default"]).dropna()
    if len(j) >= 6 and (j.best != j.default).any():
        from scipy.stats import wilcoxon
        print(f"  best vs Sea-Bird default: smaller |dS| in {(j.best < j.default).sum()} of {len(j)} casts,"
              f" Wilcoxon p = {wilcoxon(j.best, j.default).pvalue:.2g}")

    def grid(title, cell):
        print(f"\n  {title}; rows: T advance (s), columns: alpha")
        print("          " + "".join(f"{al:>8.3f}" for al in alphas))
        for adv in advs:
            cells = []
            for al in alphas:
                s = summ[(summ.adv == adv) & (summ.alpha == al)]
                cells.append(cell(s.loc[s.med_abs.idxmin()], al) if len(s) else "       .")
            print(f"   {adv:6.3f} " + "".join(cells))
    grid("pooled median |dS| x 1000 (best 1/beta for each cell)", lambda x, al: f"{1000 * x.med_abs:8.1f}")
    grid("pooled median signed x 1000 at that 1/beta (positive: down saltier than up)",
         lambda x, al: f"{1000 * x.med_signed:+8.1f}")
    grid("best 1/beta for each cell (- where alpha is 0)", lambda x, al: "       -" if al == 0 else f"{x.inv_beta:8g}")

    for tol in (0.001, 0.002):
        near = summ[summ.med_abs <= best.med_abs + tol]
        nz = near[near.alpha > 0]
        print(f"\n  settings within {tol:.3f} PSU of the best: {len(near)} of {len(summ)}; T advance "
              f"{near.adv.min():.3f} to {near.adv.max():.3f} s, alpha {near.alpha.min():.3f} to {near.alpha.max():.3f}"
              + (f", 1/beta {nz.inv_beta.min():g} to {nz.inv_beta.max():g} s" if len(nz) else ""))
    print("\n  best per cruise")
    for cr, s in per.groupby("cruise"):
        x = s.loc[s.med_abs.idxmin()]
        d = pick(s, 0.5, 0.03, 7.0)
        tail = f"   (default: |dS| {d.med_abs:.4f} signed {d.med_signed:+.4f})" if d is not None else ""
        print(f"    {cr}: T advance {x.adv:.3f}, alpha {x.alpha:.3f}, 1/beta {ibs(x)}:"
              f" |dS| {x.med_abs:.4f} signed {x.med_signed:+.4f}{tail}")
    if a.boot:
        bootstrap(r, a.boot)
    print(f"\nWrote {out / 'scan_percast.csv'} and {out / 'scan_summary.csv'}; {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
