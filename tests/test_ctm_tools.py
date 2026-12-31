"""suncat.sbe.emulate, suncat.qc.downup and tools/ctm_scan.py, ctm_downup.py, ctm_effect.py on planted casts."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from suncat.calc.salinity import practical_salinity
from suncat.qc.downup import bin_seconds, downup_metrics
from suncat.sbe.emulate import BAD_FLAG, align, cell_thermal_mass, is_bad

REPO = Path(__file__).resolve().parents[1]
DT = 0.25


def test_cell_thermal_mass_is_sea_birds_recursion():
    rng = np.random.default_rng(0)
    T = 20 + np.cumsum(rng.normal(0, 0.05, 500))
    C = 5 + rng.normal(0, 0.01, 500)
    alpha, inv_beta = 0.03, 7.0
    a = 2 * alpha / (DT / inv_beta + 2)
    b = 1 - 2 * a / alpha
    ctm, ref = 0.0, np.empty(500)
    for n in range(500):
        dT = T[n] - T[n - 1] if n else 0.0
        ctm = -b * ctm + a * 0.1 * (1 + 0.006 * (T[n] - 20)) * dT
        ref[n] = C[n] + ctm
    assert np.allclose(cell_thermal_mass(C, T, DT, alpha, inv_beta), ref, atol=1e-12)
    assert np.array_equal(cell_thermal_mass(C, T, DT, 0.0, 7.0), C)
    T2 = T.copy()
    T2[-3:] = np.nan                                            # no aligned temperature: C left as it was
    out = cell_thermal_mass(C, T2, DT, alpha, inv_beta)
    assert np.array_equal(out[-3:], C[-3:]) and np.allclose(out[:-3], ref[:-3], atol=1e-12)


def test_align_whole_and_fractional_advance():
    t = np.arange(40) * DT
    x = np.sin(t)
    assert np.allclose(align(t, x, 0.5)[:-2], x[2:]) and np.isnan(align(t, x, 0.5)[-2:]).all()
    frac = align(t, x, 0.575)
    assert np.allclose(frac[:-3], np.interp(t[:-3] + 0.575, t, x)) and np.isnan(frac[-3:]).all()
    y = x.copy()
    y[10] = BAD_FLAG
    assert is_bad(y)[10] and is_bad(np.array([np.nan]))[0] and not is_bad(np.array([0.0]))[0]
    assert np.isnan(align(t, y, 0.0)[10])


def _cond(S, T, p):
    """Conductivity (S/m) for practical salinity S, by Newton's method on PSS-78."""
    C = np.full_like(np.asarray(S, float), 4.5)
    for _ in range(30):
        f = practical_salinity(C, T, p) - S
        C = C - f / ((practical_salinity(C + 1e-6, T, p) - practical_salinity(C, T, p)) / 1e-6)
    return C


def _cast(n_down=600, n_up=600, lag=0.0, err=0.0, seed=0):
    """A 1 Hz cast through a thermocline. Salinity is computed from the true conductivity and the thermometer's
    reading (lagging by `lag` s), then err * (rate of temperature change) is added."""
    rng = np.random.default_rng(seed)
    p = np.r_[np.linspace(1, 150, n_down), np.linspace(150, 1, n_up)]
    t = np.arange(p.size, dtype=float)
    T = 27 - 12 / (1 + np.exp(-(p - 40) / 4))
    C = _cond(35.0 + 0.04 * (27 - T), T, p)
    Tm = np.interp(t - lag, t, T)
    S = practical_salinity(C, Tm, p)
    return t, p, Tm, S + err * np.gradient(T, t) + rng.normal(0, 2e-4, p.size)


def test_downup_sign_follows_the_error():
    base = downup_metrics(*_cast())
    assert abs(base["th_signed"]) < 1e-3 and base["n_th"] > 20
    hi = downup_metrics(*_cast(err=-0.05))      # too little correction: down (cooling) reads high
    lo = downup_metrics(*_cast(err=+0.05))
    assert hi["th_signed"] > 0.005 and lo["th_signed"] < -0.005
    assert downup_metrics(*_cast(lag=1.0))["th_signed"] < -0.005   # a lagging thermometer: down reads low
    assert np.isnan(downup_metrics([0, 1], [1, 2], [20, 19], [35, 35])["th_abs"])
    tb, pb = bin_seconds(np.array([0.0, 0.25, 0.5, 1.0, 1.25]), np.array([1.0, 2, 3, 4, 6]))
    assert np.allclose(tb, [0.25, 1.125]) and np.allclose(pb, [2.0, 5.0])


# ---------------------------------------------------------------- the three tools on a planted cruise
def _cnv(path: Path, cols: dict, extra=(), fmt=None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    names = list(cols)
    head = ["* Sea-Bird SBE19plus", "# interval = seconds: 0.25", f"# nquan = {len(names)}"] + \
           [f"# name {i} = {n}: x" for i, n in enumerate(names)] + ["# bad_flag = -9.990e-29", *extra, "*END*"]
    fmt = fmt or {}
    rows = ["".join(fmt.get(n, "{:12.6f}").format(v) for n, v in zip(names, r)) for r in zip(*cols.values())]
    path.write_text("\n".join(head + rows) + "\n", encoding="latin-1")


def _planted_cruise(root: Path, sandbox: Path, cruise="ZZ_09", n=4):
    """Casts whose thermometer lags 0.5 s and whose cell has thermal mass alpha 0.02, 1/beta 8; the products
    were made at 0.5 s and 0.03 / 7, the sandbox at 0.5 s and 0.02 / 8 (headers say so)."""
    rng = np.random.default_rng(3)
    base = root / "cruises" / cruise
    for k in range(1, n + 1):
        name = f"{cruise}_CTD_{k:02d}"
        p = np.r_[np.full(120, 2.0), np.arange(2, 120 + 5 * k, 0.8 * DT), np.arange(120 + 5 * k, 0.5, -0.6 * DT)]
        t = np.arange(p.size) * DT
        Tt = 27 - 12 / (1 + np.exp(-(p - 30 - 2 * k) / 4))
        St = 35.0 + 0.04 * (27 - Tt) - 0.0008 * (27 - Tt) ** 2
        Ct = _cond(St, Tt, p)
        Tm = np.round(np.interp(t - 0.5, t, Tt) + rng.normal(0, 2e-4, t.size), 4)
        Cm = np.round(Ct - (cell_thermal_mass(Ct, Tt, DT, 0.02, 8.0) - Ct), 6)
        F = {"timeS": t, "prdM": p, "tv290C": Tm, "c0S/m": Cm}
        _cnv(base / f"L1/CTD/Filter/{name}_filt.cnv", F)
        Ta = align(t, Tm, 0.5)
        for where, (al, ib) in ((base, (0.03, 7.0)), (sandbox / "cruises" / cruise, (0.02, 8.0))):
            hdr = ["# alignctd_adv = tv290C 0.500, sbeox0V 5.000", f"# celltm_alpha = {al:.4f}, 0.0000",
                   f"# celltm_tau = {ib:.4f}, 0.0000"]
            Tw = np.where(np.isnan(Ta), BAD_FLAG, np.round(Ta, 4))
            Cc = np.round(cell_thermal_mass(Cm, Ta, DT, al, ib), 6)
            _cnv(where / f"L1/CTD/Align_CTD/{name}_al.cnv", {**F, "tv290C": Tw}, hdr[:1])
            _cnv(where / f"L1/CTD/Cell_tm/{name}_ctm.cnv", {**F, "tv290C": Tw, "c0S/m": Cc}, hdr)
            win = slice(150, t.size)
            flag = np.zeros(t.size)[win]
            _cnv(where / f"L1/CTD/Loop_Edit/{name}_loop.cnv", {"timeS": t[win], "prdM": p[win], "flag": flag})
            S = practical_salinity(Cc[win], np.nan_to_num(Ta[win], nan=20.0), p[win])
            _cnv(where / f"L1/CTD/Derived/{name}_der.cnv", {"timeS": t[win], "prdM": p[win], "sal00": np.round(S, 4)})
            tb, pb, Tb, Sb = bin_seconds(t[win][:-3], p[win][:-3], Ta[win][:-3], S[:-3])
            _cnv(where / f"L1/CTD/CTD_1s/{name}_1s.cnv", {"timeS": tb, "prdM": pb, "tv290C": Tb, "sal00": Sb})
            dn = np.arange(tb.size) <= np.argmax(pb)
            bins = np.round(pb[dn])
            u = np.unique(bins)
            m = lambda v: np.array([v[dn][bins == b].mean() for b in u])
            _cnv(where / f"L3/CTD/CTD_1m_down/{name}_1m_down.cnv",
                 {"prdM": m(pb), "tv290C": m(Tb), "sal00": m(Sb), "sigma-\xe900": m(Sb) * 0.76 - 3})
    return base


def _run(tool, *args, root):
    r = subprocess.run([sys.executable, str(REPO / "tools" / tool), *map(str, args)], capture_output=True, text=True,
                       timeout=300, env=dict(os.environ, CTD_PIPELINE_ROOT=str(root), CTD_PIPELINE_LAYOUT="v2"))
    return r.returncode, r.stdout + r.stderr


@pytest.fixture(scope="module")
def planted(tmp_path_factory):
    root = tmp_path_factory.mktemp("ctm")
    (root / "metadata").mkdir()
    sandbox = root / "sb" / "ZZ_09" / "repo"
    _planted_cruise(root, sandbox)
    return root, str(root / "sb" / "{cruise}" / "repo")


def test_ctm_scan_validates_and_finds_the_planted_setting(planted, tmp_path):
    root, sb = planted
    code, out = _run("ctm_scan.py", "ZZ_09", "--quick", "--boot", "50", "--sandbox", sb, "--out", tmp_path, root=root)
    assert code == 0, out
    assert "real: advance 0.5 s, alpha 0.03, 1/beta 7 (file headers)" in out
    assert "sandbox: advance 0.5 s, alpha 0.02, 1/beta 8 (file headers)" in out
    assert "NOT REPRODUCED" not in out
    assert "best: T advance 0.500 s, alpha 0.020, 1/beta 8:" in out
    assert (tmp_path / "scan_summary.csv").is_file()


def test_ctm_downup_and_effect_compare_real_and_sandbox(planted):
    root, sb = planted
    code, out = _run("ctm_downup.py", "ZZ_09", "--sandbox", sb, root=root)
    assert code == 0, out
    real = next(l for l in out.splitlines() if l.strip().startswith("real products")).split()
    sand = next(l for l in out.splitlines() if l.strip().startswith("sandbox")).split()
    assert abs(float(sand[1])) < abs(float(real[2])) and float(sand[2]) < float(real[3])   # sandbox legs agree better
    code, out = _run("ctm_effect.py", "ZZ_09", "--casts", "--sandbox", sb, root=root)
    assert code == 0, out
    assert "ZZ_09: 4 casts" in out and "temperature moved at most 0.00000" in out
