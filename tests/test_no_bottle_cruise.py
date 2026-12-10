"""A cruise whose bottle nitrate is not back yet (P45_08, Dec 2026) still gets its SUNA timing diagnostics.

step02b fits tau with no calibration at all (a gain and an offset leave the fitted tau unchanged), and
step03_nitrate_qc writes L2/nitrate under an ADOPTED calibration without a bottle table, so
tools/diagnose_suna_lag.py has frames to read. A FIT calibration without bottles still writes nothing. Runs the real
notebooks on a copy of cruises/_EXAMPLE with its bottle table removed; nothing is written into the repo. Skipped
where the notebook runner (nbclient, ipykernel) is not installed.
"""
from __future__ import annotations

import json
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
NB = REPO / "processing_scripts" / "notebook"


def _run(step: str, env: dict) -> str:
    r = subprocess.run([sys.executable, str(REPO / "tools" / "run_notebook.py"), str(NB / f"{step}.ipynb"),
                        "--set", "CRUISE_ID=_EXAMPLE", "--timeout", "300"],
                       env=env, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, f"{step} failed:\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}"
    return r.stdout


@pytest.fixture(scope="module")
def no_bottles(tmp_path_factory):
    root = tmp_path_factory.mktemp("no_bottle_root")
    shutil.copytree(REPO / "cruises" / "_EXAMPLE", root / "cruises" / "_EXAMPLE")
    shutil.copytree(REPO / "metadata" / "calibration", root / "metadata" / "calibration")
    cruise = root / "cruises" / "_EXAMPLE"
    shutil.rmtree(cruise / "metadata" / "bottle_nitrate")
    env = dict(os.environ, CTD_PIPELINE_ROOT=str(root), MPLBACKEND="Agg", SUNCAT_HEADLESS="1")
    for step in ("suna/step01_suna_spectral_qc", "step02_merge_ctd_suna", "suna/step02_suna_colocation"):
        _run(step, env)
    return cruise, env


def _set_cal(cruise: Path, rec: dict | None) -> None:
    f = cruise / "metadata" / "suna_calibration.json"
    if rec is None:
        f.unlink(missing_ok=True)
    else:
        f.write_text(json.dumps(rec), encoding="utf-8")


def test_fit_without_bottles_writes_no_nitrate(no_bottles):
    cruise, env = no_bottles
    _set_cal(cruise, {"mode": "fit"})
    shutil.rmtree(cruise / "L2" / "nitrate", ignore_errors=True)
    out = _run("step03_nitrate_qc", env)
    assert "calibration is FIT -> Stage 1 product only" in out
    assert not list((cruise / "L2" / "nitrate").glob("*_nitrate_QC.csv"))


def test_adopted_without_bottles_writes_nitrate_as_stated(no_bottles):
    cruise, env = no_bottles
    _set_cal(cruise, {"mode": "adopted", "a1": 1.0, "a0": 0.0, "source": "PROVISIONAL: onboard values, no bottles"})
    out = _run("step03_nitrate_qc", env)
    assert "No bottle table: ADOPTED calibration applied as stated" in out
    files = sorted((cruise / "L2" / "nitrate").glob("*_nitrate_QC.csv"))
    assert len(files) == 3
    for f in files:
        d = pd.read_csv(f, encoding="utf-8-sig")
        k = d["no3_stage1"].notna()
        assert k.any() and np.allclose(d.loc[k, "no3_qc"], d.loc[k, "no3_stage1"])   # identity: onboard values kept


def test_step02b_runs_with_no_stated_calibration(no_bottles):
    cruise, env = no_bottles
    _set_cal(cruise, None)
    out = _run("suna/step02b_suna_response_correction", env)
    assert "stated calibration: none yet" in out
