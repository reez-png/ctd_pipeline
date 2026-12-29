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
    if not (REPO / ".git").exists():
        pytest.skip("not a git checkout (a source archive)")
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


def test_allowed_patterns_stay_inside_one_folder():
    assert rules("cruises/P45_06/metadata/x_TEMPLATE.csv") == set()
    assert rules("cruises/P45_06/L2/metadata/x_TEMPLATE.csv") == {"data"}       # * no longer crosses folders
    assert rules("cruises/P45_06/L2/x/metadata/suna_cast_map.csv") == {"data"}
    assert rules("cruises/P45_06/Instrument_Calibration_Files/old/SNA2503C.cal") == set()   # ** does
    assert rules("cruises/P45_06/L0/CTD/.gitkeep") == set()


def test_more_data_types_and_key_files_are_refused():
    for path in ("notes/profile.asc", "x/run.log", "a/b.xlsb", "fig/map.tif", "fig/plot.svg", "c.xml", "m.docx"):
        assert rules(path) == {"data"}, path
    for path in (".env", "config/.env.local", "keys/server.pem", "id_rsa", "tools/.pypirc"):
        assert "secret" in rules(path), path
    assert rules("README.md") == set() and rules("requirements.txt") == set()


def test_more_key_shapes_are_refused():
    shapes = ["sk-" + "proj-" + "D" * 30, "AI" + "za" + "E" * 35, "xo" + "xb-" + "1" * 12,
              "hf" + "_" + "F" * 32, "-----BEGIN " + "PGP PRIVATE KEY BLOCK-----"]
    for s in shapes:
        assert rules("notes.md", s.encode()) == {"secret"}, s[:6]


def test_pasted_images_in_notebooks_are_refused():
    nb = {"cells": [{"cell_type": "markdown", "source": "![x](attachment:a.png)",
                     "attachments": {"a.png": {"image/png": "iVBOR"}}}], "metadata": {}}
    (rule, detail), = dg.check("a.ipynb", json.dumps(nb).encode())
    assert rule == "notebook" and "attachments" in detail


def test_an_existing_hook_is_not_overwritten(tmp_repo):
    hooks = tmp_repo / ".git" / "hooks"
    hooks.mkdir(parents=True, exist_ok=True)
    (hooks / "pre-commit").write_text("#!/bin/sh\necho someone else's hook\n", encoding="utf-8")
    with pytest.raises(dg.HookExists):
        dg.install_hook()
    assert "someone else" in (hooks / "pre-commit").read_text(encoding="utf-8")
    assert dg.main(["--install-hook"]) == 1
    dg.install_hook(force=True)
    assert dg.HOOK_MARK in (hooks / "pre-commit").read_text(encoding="utf-8")
    assert len(list(hooks.glob("pre-commit.bak-*"))) == 1
    dg.install_hook()                                       # our own hook is simply rewritten



def test_the_memo_is_allowed_by_name_and_no_other_docx():
    assert rules("docs/CTD_pipeline_v2_decisions_memo.docx") == set()
    assert rules("docs/another_memo.docx") == {"data"}
    assert rules("docs/old/CTD_pipeline_v2_decisions_memo.docx") == {"data"}


def test_key_file_names_match_private_keys_not_their_harmless_neighbours():
    for path in (".netrc", "home/.npmrc", "certs/server.key", "id_ed25519", "keys/id_dsa", "id_ecdsa",
                 "certs/a.p12", "certs/b.pfx", "id_rsa.bak", "old/id_rsa_old", "id_ed25519-backup"):
        assert "secret" in rules(path), path
    for path in ("id_rsa.pub", "keys/id_ed25519.pub", "id_ecdsa.pub", ".env.example", "config/.env.template",
                 ".env.sample"):
        assert "secret" not in rules(path), path


def test_a_path_git_cannot_read_fails_the_check(tmp_repo, monkeypatch):
    _stage(tmp_repo, "src/ok.py", b"print(1)\n")
    real = dg.read_index
    monkeypatch.setattr(dg, "read_index", lambda paths: {k: v for k, v in real(paths).items() if k != "src/ok.py"})
    assert dg.run(changed_only=True) == [("src/ok.py", "unread", "git could not give its content, so it was not checked")]


def test_a_real_submodule_entry_fails_the_check(tmp_repo):
    _stage(tmp_repo, "src/ok.py", b"print(1)\n")
    subprocess.run(["git", "-C", str(tmp_repo), "update-index", "--add", "--cacheinfo",
                    "160000," + "1" * 40 + ",vendor/sub"], check=True)
    for changed_only in (True, False):
        found = dg.run(changed_only=changed_only)
        assert [(p, r) for p, r, _ in found] == [("vendor/sub", "unread")]
        assert "submodule" in found[0][2]


def test_two_forced_installs_keep_both_foreign_hooks(tmp_repo):
    hooks = tmp_repo / ".git" / "hooks"
    hooks.mkdir(parents=True, exist_ok=True)
    for _ in range(2):
        (hooks / "pre-commit").write_text("#!/bin/sh\necho foreign\n", encoding="utf-8")
        dg.install_hook(force=True)
    assert len(list(hooks.glob("pre-commit.bak-*"))) == 2
