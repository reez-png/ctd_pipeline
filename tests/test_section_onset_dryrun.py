"""tools/section_onset_dryrun.py on a planted cruise: it recomputes the current Section start, finds the new one,
and changes no file but its own audit table."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from suncat.section import legacy_descent_onset

REPO = Path(__file__).resolve().parents[1]
FS = 4.0


def _seg(p0, p1, s):
    return np.linspace(p0, p1, int(round(s * FS)))


def _write(path, p, flag_col=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    head = ["* Sea-Bird SBE19plus Data File:", "# nquan = 3", "# name 0 = prdM: Pressure, Strain Gauge [db]",
            "# name 1 = flECO-AFL1: Fluorescence", "# name 2 = flag:  0.000e+00", "# interval = seconds: 0.25",
            "*END*"]
    rows = [f"{v:11.3f}{(-70560.0 if i == 7 else 0.5):11.4f}{0.0:11.3e}" for i, v in enumerate(p)]
    path.write_bytes(("\r\n".join(head + rows) + "\r\n").encode("latin-1"))


def test_dryrun_reports_old_and_new_starts(tmp_path):
    rng = np.random.default_rng(1)
    # cast 01: soak at 8, back to 1, pause at 70 m on the way to 88 (the old rule starts at the pause)
    p1 = np.concatenate([_seg(-0.1, -0.1, 30), _seg(0, 8, 20), _seg(8, 8, 60), _seg(8, 1, 15), _seg(1, 1, 10),
                         _seg(1, 70, 140), _seg(70, 70, 30), _seg(70, 88, 40), _seg(88, 0, 200)])
    p1 = p1 + rng.normal(0, .01, p1.size)
    # cast 02: a stall at the bottom (the old rule falls back to 8 dbar)
    p2 = np.concatenate([_seg(-0.1, -0.1, 30), _seg(0, 8, 20), _seg(8, 8, 60), _seg(8, 1, 15), _seg(1, 1, 10),
                         _seg(1, 100, 200), _seg(100, 100, 40), _seg(100, 0, 220)])
    p2 = p2 + rng.normal(0, .03, p2.size)
    # cast 03: shallow (30 m) with a soak at 11 m: the old floor started before the soak
    p3 = np.concatenate([_seg(-0.1, -0.1, 20), _seg(0, 11, 20), _seg(11, 11, 60), _seg(11, 1, 20), _seg(1, 1, 5),
                         _seg(1, 30, 60), _seg(30, 0, 60)])
    p3 = p3 + rng.normal(0, .01, p3.size)
    cdir = tmp_path / "cruises" / "ZZ_01"
    old3 = int(np.where(p3[:int(np.argmax(p3)) + 1] >= 5.0)[0][0])
    for cast, p, old in (("ZZ_01_CTD_01", p1, None), ("ZZ_01_CTD_02", p2, None), ("ZZ_01_CTD_03", p3, old3)):
        _write(cdir / "L1" / "CTD" / "Cell_tm" / f"{cast}_ctm.cnv", p)
        o = min(legacy_descent_onset(p, FS), old) if old is not None else legacy_descent_onset(p, FS)
        _write(cdir / "L1" / "CTD" / "Section" / f"{cast.lower()}_sec.cnv", p[o:])
    before = {f: f.read_bytes() for f in cdir.rglob("*.cnv")}
    env = dict(os.environ, CTD_PIPELINE_ROOT=str(tmp_path), SUNCAT_CTD_ROOT=str(tmp_path))
    r = subprocess.run([sys.executable, str(REPO / "tools" / "section_onset_dryrun.py"), "ZZ_01"],
                       env=env, capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stdout + r.stderr
    T = pd.read_csv(cdir / "_audit" / "section_onset_dryrun.csv").set_index("cast")
    T.index = T.index.str.upper()
    assert T.loc["ZZ_01_CTD_01", "old"] > 60 and T.loc["ZZ_01_CTD_01", "new"] < 1.6
    assert 7.5 < T.loc["ZZ_01_CTD_02", "old"] < 8.0 and T.loc["ZZ_01_CTD_02", "new"] < 1.6
    assert (T["now"] - T["old"]).abs().max() < 0.05                  # the old rule reproduces the Section files
    assert (T["made_by"] == "old rule").all()
    assert (T["note"].fillna("") == "").all() and (T["floor"].fillna("") == "").all()
    assert 4.9 < T.loc["ZZ_01_CTD_03", "old"] < 5.3 and T.loc["ZZ_01_CTD_03", "new"] < 1.6
    assert T.loc["ZZ_01_CTD_03", "new_scan"] > T.loc["ZZ_01_CTD_03", "old_scan"] + 60 * FS   # after the soak
    assert "3 of 3 casts start at least 0.5 dbar shallower" in r.stdout
    assert {f: f.read_bytes() for f in cdir.rglob("*.cnv")} == before   # reads only
