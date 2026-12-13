"""step05 reports no DCM for a cast whose fluorometer recorded nothing (one constant value: P45_07 casts 13 to 31,
P45_08 casts 01 to 07); it used to report the first bin as the "maximum". Runs the real notebook on a copy of
cruises/_EXAMPLE with one cast's fluorescence set to a constant; the other casts' DCMs are unchanged. Nothing is
written into the repo. Skipped where nbclient and ipykernel are not installed."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("nbclient")
pytest.importorskip("ipykernel")

REPO = Path(__file__).resolve().parents[1]
NB = REPO / "processing_scripts" / "notebook" / "step05_profile_diagnostics.ipynb"


def _run(root: Path) -> pd.DataFrame:
    env = dict(os.environ, CTD_PIPELINE_ROOT=str(root), MPLBACKEND="Agg", SUNCAT_HEADLESS="1")
    r = subprocess.run([sys.executable, str(REPO / "tools" / "run_notebook.py"), str(NB), "--set", "CRUISE_ID=_EXAMPLE",
                        "--timeout", "300"], env=env, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, f"step05 failed:\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}"
    return pd.read_csv(root / "cruises" / "_EXAMPLE" / "_audit" / "profile_diagnostics.csv").set_index("cast_id")


def _flatten_fluorescence(cnv: Path, value: float) -> None:
    head, body = cnv.read_text(encoding="latin-1").split("*END*", 1)
    names = [ln.split("=", 1)[1].split(":")[0].strip() for ln in head.splitlines() if ln.startswith("# name ")]
    k = names.index("flECO-AFL")
    rows = []
    for ln in body.splitlines():
        v = ln.split()
        if len(v) == len(names):
            v[k] = f"{value:.4f}"
            ln = "".join(f"{x:>11}" for x in v)
        rows.append(ln)
    cnv.write_text(head + "*END*" + "\n".join(rows) + "\n", encoding="latin-1")


def test_no_dcm_from_a_dead_fluorometer(tmp_path):
    good, dead = tmp_path / "good", tmp_path / "dead"
    for root in (good, dead):
        shutil.copytree(REPO / "cruises" / "_EXAMPLE", root / "cruises" / "_EXAMPLE")
    _flatten_fluorescence(dead / "cruises" / "_EXAMPLE" / "L3" / "CTD" / "CTD_1m_down" / "_EXAMPLE_CTD_02_1m_down.cnv",
                          -0.3966)
    a, b = _run(good), _run(dead)
    assert np.isfinite(a.loc["_EXAMPLE_CTD_02", "dcm_depth_m"])          # a real profile keeps its DCM
    assert np.isnan(b.loc["_EXAMPLE_CTD_02", "dcm_depth_m"]) and np.isnan(b.loc["_EXAMPLE_CTD_02", "dcm_fluor_value"])
    assert str(b.loc["_EXAMPLE_CTD_02", "dcm_note"]).startswith("no DCM: fluorescence flat or not positive")
    for c in ("_EXAMPLE_CTD_01", "_EXAMPLE_CTD_03"):
        assert b.loc[c, "dcm_depth_m"] == a.loc[c, "dcm_depth_m"]
    assert b.loc["_EXAMPLE_CTD_02", "thermocline_depth_m"] == a.loc["_EXAMPLE_CTD_02", "thermocline_depth_m"]
