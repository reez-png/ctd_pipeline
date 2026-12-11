"""tools/compare_products.py and tools/near_surface_legs_check.py on planted products."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]


def _cnv(path: Path, cols: dict, extra=()) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    names = list(cols)
    head = ["* Sea-Bird", f"# nquan = {len(names)}"] + [f"# name {i} = {n}: x" for i, n in enumerate(names)] + \
           ["# bad_flag = -9.990e-29", *extra, "*END*"]
    rows = ["".join(f"{v:11.4f}" for v in r) for r in zip(*cols.values())]
    path.write_text("\n".join(head + rows) + "\n", encoding="latin-1")


def _run(args, env=None):
    r = subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True, timeout=120,
                       env=dict(os.environ, **(env or {})))
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def test_compare_products_keys_rows_and_reports_added_and_moved(tmp_path):
    b0, b1 = tmp_path / "before", tmp_path / "after"
    t = np.arange(100.0)
    _cnv(b0 / "L1/CTD/CTD_1s/X_CTD_01_1s.cnv", {"timeS": t[10:], "prdM": t[10:] * 0.5, "t090C": 20 - t[10:] * .01})
    t1 = 20 - t * .01; t1[50] += 0.5                          # one shared row moved
    _cnv(b1 / "L1/CTD/CTD_1s/X_CTD_01_1s.cnv", {"timeS": t, "prdM": t * 0.5, "t090C": t1})
    q = pd.DataFrame({"time_utc": pd.date_range("2026-01-01", periods=20, freq="s").astype(str), "no3_qc": np.arange(20.)})
    (b0 / "L2/nitrate").mkdir(parents=True); (b1 / "L2/nitrate").mkdir(parents=True)
    q.iloc[3:].to_csv(b0 / "L2/nitrate/X_CTD_01_nitrate_QC.csv", index=False)
    q.to_csv(b1 / "L2/nitrate/X_CTD_01_nitrate_QC.csv", index=False)
    for root in (b0, b1):                                    # a CSV that is not a plain table is reported, not fatal
        (root / "L3/CTD/profiles_readable").mkdir(parents=True)
        (root / "L3/CTD/profiles_readable/X_readable.csv").write_text("a,b,c\n1,2,3\n1,2,3,4\n")
    out = _run([REPO / "tools/compare_products.py", b0, b1])
    assert "X_readable.csv  not compared (ParserError" in out
    assert "X_CTD_01_1s.cnv  [timeS]  rows 90 -> 100  added 10 (0 to 9)  removed 0" in out
    assert "moved: t090C: 1 rows, max |change| 0.5, at 50 to 50" in out
    assert "X_CTD_01_nitrate_QC.csv  [time_utc]  rows 17 -> 20  added 3" in out
    assert "moved: no3_qc" not in out


def test_near_surface_legs_check_bands(tmp_path):
    cdir = tmp_path / "cruises" / "ZZ_09"
    p = np.r_[np.arange(1, 60.5, 0.5), np.arange(60, 0.5, -0.5)]
    down = np.arange(p.size) <= int(np.argmax(p))
    T = 25 - 0.1 * p + np.where(down & (p < 2), 0.05, 0.0)      # down and up differ only in the top 2 dbar
    S = 35 + 0.01 * p
    _cnv(cdir / "L1/CTD/CTD_1s/ZZ_09_CTD_01_1s.cnv", {"prdM": p, "t090C": T, "sal00": S})
    (cdir / "_audit").mkdir(parents=True)
    pd.DataFrame({"cast": ["ZZ_09_CTD_01"], "old": [8.0]}).to_csv(cdir / "_audit/section_onset_dryrun.csv", index=False)
    out = _run([REPO / "tools/near_surface_legs_check.py", "ZZ_09"], env={"CTD_PIPELINE_ROOT": str(tmp_path)})
    line = next(l for l in out.splitlines() if "CTD_01" in l)
    assert line.split("|")[1].split()[0] == "0.0500" and line.split("|")[1].split()[1] == "0.0000"
    assert "casts with both bands 1" in out


def test_compare_products_keys_bin_files_on_the_bin(tmp_path):
    # 1 m bins whose mean pressure moves a little (different scans in each bin) still match bin for bin
    b0, b1 = tmp_path / "before", tmp_path / "after"
    hdr = ["# binavg_bintype = decibars", "# binavg_binsize = 1"]
    p0 = np.arange(8, 41) + 0.03
    p1 = np.arange(1, 41) - 0.02                              # 7 bins added at the top, means shifted
    _cnv(b0 / "L3/CTD/CTD_1m_down/X_CTD_01_1m.cnv", {"prdM": p0, "t090C": 20 - p0 * .1}, hdr)
    _cnv(b1 / "L3/CTD/CTD_1m_down/X_CTD_01_1m.cnv", {"prdM": p1, "t090C": 20 - p1 * .1}, hdr)
    out = _run([REPO / "tools/compare_products.py", b0, b1])
    assert "X_CTD_01_1m.cnv  [_bin]  rows 33 -> 40  added 7 (1 to 7)  removed 0" in out
