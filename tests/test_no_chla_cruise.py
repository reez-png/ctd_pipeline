"""A cruise whose chlorophyll bottles are not back yet (P45_08, Dec 2026) runs the NPQ comparison without failing.

step07_npq_comparison used to call .groupby on the missing chlorophyll table and stop the chain (12 Dec 2026, the
P45_08 sandbox reprocess). Without an extracted-chl file it now says so and writes nothing, as
step07_productivity_calibration does. Runs the real notebook on a copy of cruises/_EXAMPLE with its chlorophyll
folder removed; nothing is written into the repo. Skipped where nbclient and ipykernel are not installed.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("nbclient")
pytest.importorskip("ipykernel")

REPO = Path(__file__).resolve().parents[1]
NB = REPO / "processing_scripts" / "notebook" / "productivity" / "step07_npq_comparison.ipynb"


def test_npq_comparison_skips_cleanly_without_chlorophyll(tmp_path):
    shutil.copytree(REPO / "cruises" / "_EXAMPLE", tmp_path / "cruises" / "_EXAMPLE")
    cruise = tmp_path / "cruises" / "_EXAMPLE"
    shutil.rmtree(cruise / "metadata" / "chla")
    env = dict(os.environ, CTD_PIPELINE_ROOT=str(tmp_path), MPLBACKEND="Agg", SUNCAT_HEADLESS="1")
    r = subprocess.run([sys.executable, str(REPO / "tools" / "run_notebook.py"), str(NB),
                        "--set", "CRUISE_ID=_EXAMPLE", "--timeout", "300"],
                       env=env, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, f"step07_npq_comparison failed:\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}"
    assert "NPQ comparison skipped" in r.stdout
    out = cruise / "_audit" / "productivity_compare"
    assert not out.exists() or not any(out.iterdir()), "wrote output without a chlorophyll file"
