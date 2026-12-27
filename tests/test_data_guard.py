"""tools/data_guard.py: what may not reach this public repository, checked on single files and on a small git
repository in a temporary folder (staged files, read through the index)."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import data_guard as dg  # noqa: E402


def rules(path: str, blob: bytes = b"x") -> set[str]:
    return {r for r, _ in dg.check(path, blob)}


def test_data_files_are_refused_unless_allowed():
    assert rules("results/P45_06_nitrate.csv") == {"data"}
    assert rules("notes/plot.png") == {"data"}
    assert rules("cruises/P45_06/L0/CTD/P45_06_CTD_01.hex") == {"data"}
    assert rules("cruises/_EXAMPLE/L0/SUNA/A9000001.CSV") == set()
    assert rules("cruises/P45_06/metadata/bottle_nitrate/P45_06_bottle_nitrate_TEMPLATE.csv") == set()
    assert rules("cruises/P45_06/metadata/suna_cast_map.csv") == set()
    assert rules("cruises/P45_06/Instrument_Calibration_Files/SNA2503C.cal") == set()


def test_anything_else_in_a_real_cruise_folder_is_refused():
    assert rules("cruises/P45_06/metadata/suna_calibration.json") == {"cruise"}
    assert rules("cruises/P45_09/notes.txt") == {"cruise"}
    assert rules("cruises/_TEMPLATE/metadata/suna_calibration.json") == set()


def test_notebooks_with_outputs_or_widget_state_are_refused():
    clean = {"cells": [{"cell_type": "code", "outputs": [], "execution_count": None, "source": "x"}], "metadata": {}}
    ran = {"cells": [{"cell_type": "code", "outputs": [{"output_type": "stream", "text": "1.23"}],
                      "execution_count": 3, "source": "x"}], "metadata": {"widgets": {}}}
    assert rules("a.ipynb", json.dumps(clean).encode()) == set()
    (rule, detail), = dg.check("a.ipynb", json.dumps(ran).encode())
    assert rule == "notebook" and "outputs" in detail and "execution counts" in detail and "widget" in detail


def test_large_files_and_secrets_are_refused():
    assert "size" in rules("docs/big.md", b"a" * (dg.MAX_BYTES + 1))
    token = "sk-" + "ant-" + "A" * 40                         # built here so this file holds no token-shaped text
    assert rules("notes.md", f"key = {token}\n".encode()) == {"secret"}
    gh = "gh" + "p_" + "B" * 36
    assert rules("config.ps1", gh.encode()) == {"secret"}
    assert rules("notes.md", b"sk-ant-short") == set()


def test_the_repository_as_it_is_passes():
    assert dg.run(changed_only=False) == []


@pytest.fixture
def tmp_repo(tmp_path, monkeypatch):
    r = tmp_path / "repo"
    r.mkdir()
    for args in (["init", "-q"], ["config", "user.email", "t@t"], ["config", "user.name", "t"]):
        subprocess.run(["git", "-C", str(r), *args], check=True)
    monkeypatch.setattr(dg, "REPO", r)
    return r


def _stage(r: Path, path: str, data: bytes) -> None:
    f = r / path
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_bytes(data)
    subprocess.run(["git", "-C", str(r), "add", "-f", path], check=True)


def test_staged_files_are_read_from_the_index(tmp_repo):
    _stage(tmp_repo, "src/ok.py", b"print(1)\n")
    assert dg.run(changed_only=True) == []
    _stage(tmp_repo, "cruises/P45_09/L1/x.cnv", b"* data\n")
    (tmp_repo / "src" / "ok.py").write_bytes(b"sk-" + b"ant-" + b"C" * 30)    # changed on disk, not staged
    found = dg.run(changed_only=True)
    assert [(p, r) for p, r, _ in found] == [("cruises/P45_09/L1/x.cnv", "data")]
    assert dg.main(["--staged"]) == 1


def test_the_hook_is_written_and_runs_the_staged_check(tmp_repo):
    hook = dg.install_hook()
    text = hook.read_text(encoding="utf-8")
    assert hook.name == "pre-commit" and "data_guard.py --staged" in text and text.startswith("#!/bin/sh")
