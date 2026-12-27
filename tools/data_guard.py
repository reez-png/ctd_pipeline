"""Stop cruise data, notebook outputs and secrets from reaching this public repository.

    python tools/data_guard.py --staged          # what the next commit would add or change (the pre-commit hook)
    python tools/data_guard.py --all             # every tracked file (GitHub Actions, on every push and PR)
    python tools/data_guard.py --install-hook    # run --staged before every commit on this computer

Reads what git would commit (the index), not the working files, so a notebook saved in JupyterLab with its outputs
is judged after nbstripout has cleaned it. Exits 1 and lists each problem, with the rule it broke, if any file:
  data       is a data or instrument file (.csv, .cnv, .hex, .btl, .xlsx, .nc, .mat, archives, images ...), unless
             it is on the short list of allowed paths below (templates, the synthetic _EXAMPLE cruise, calibration
             files, the SUNA file-to-cast maps)
  cruise     sits in a real cruise folder (cruises/<id>/, id not starting with _) outside that list
  notebook   is a notebook with outputs, execution counts or saved widget state
  size       is larger than 2 MB
  secret     holds something shaped like an API key, token or private key

Where it protects: the hook stops a commit on this computer, before anything is pushed. The GitHub check runs after
a push, when the files are already on GitHub in that branch; it keeps them out of main, but a pushed file must still
be removed from the branch and, if it was data, the branch deleted. So install the hook on every computer.
To allow a new kind of file, add its path to ALLOWED here, in a pull request where the reason is written down.
"""
from __future__ import annotations

import argparse
import fnmatch
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MAX_BYTES = 2 * 1024 * 1024

DATA_EXT = {".csv", ".tsv", ".xlsx", ".xls", ".xlsm", ".nc", ".mat", ".dat", ".hex", ".cnv", ".btl", ".ros",
            ".bl", ".hdr", ".afm", ".bin", ".sed", ".zip", ".gz", ".tar", ".tgz", ".7z", ".png", ".jpg", ".jpeg",
            ".pdf", ".h5", ".hdf5", ".parquet", ".feather", ".pkl", ".pickle", ".npy", ".npz", ".db", ".sqlite"}

# Paths allowed despite the rules above (fnmatch patterns on the repo-relative path, / separators).
ALLOWED = (
    "cruises/_EXAMPLE/*",                              # synthetic example cruise, no real data
    "cruises/_TEMPLATE/*",                             # empty templates
    "cruises/*/metadata/*_TEMPLATE.csv",
    "cruises/*/metadata/*/*_TEMPLATE.csv",
    "cruises/*/metadata/suna_cast_map.csv",            # SUNA file names to cast ids, no measurements
    "cruises/*/Instrument_Calibration_Files/*",        # manufacturer calibration and configuration files
    "cruises/*/.gitkeep", "cruises/*/*/.gitkeep",
    "tests/fixtures/*",                                # small synthetic test inputs
)

SECRETS = (
    ("Anthropic API key or token", re.compile(r"sk-ant-[A-Za-z0-9_\-]{20,}")),
    ("GitHub token", re.compile(r"\b(?:ghp|gho|ghu|ghs|ghr)_[A-Za-z0-9]{30,}")),
    ("GitHub fine-grained token", re.compile(r"github_pat_[A-Za-z0-9_]{30,}")),
    ("AWS access key", re.compile(r"\bAKIA[0-9A-Z]{16}\b")),
    ("private key", re.compile(r"-----BEGIN (?:RSA |EC |OPENSSH |DSA )?PRIVATE KEY-----")),
)


def _git(*args: str, input: bytes | None = None) -> bytes:
    return subprocess.run(["git", "-C", str(REPO), *args], input=input, capture_output=True, check=True).stdout


def allowed(path: str) -> bool:
    return any(fnmatch.fnmatchcase(path, pat) for pat in ALLOWED)


def real_cruise(path: str) -> bool:
    parts = path.split("/")
    return len(parts) > 2 and parts[0] == "cruises" and not parts[1].startswith("_")


def notebook_problem(blob: bytes) -> str:
    try:
        nb = json.loads(blob.decode("utf-8"))
    except (UnicodeDecodeError, ValueError):
        return "not readable as a notebook"
    bad = []
    for c in nb.get("cells", []):
        if c.get("cell_type") == "code":
            if c.get("outputs"):
                bad.append("outputs")
            if c.get("execution_count") is not None:
                bad.append("execution counts")
    if "widgets" in nb.get("metadata", {}):
        bad.append("saved widget state")
    return ", ".join(sorted(set(bad)))


def check(path: str, blob: bytes) -> list[tuple[str, str]]:
    """The rules broken by one file, as (rule, detail)."""
    out = []
    ext = Path(path).suffix.lower()
    ok = allowed(path)
    if ext in DATA_EXT and not ok:
        out.append(("data", f"{ext} files are data, figures or archives"))
    elif real_cruise(path) and not ok:
        out.append(("cruise", "inside a real cruise folder"))
    if ext == ".ipynb":
        p = notebook_problem(blob)
        if p:
            out.append(("notebook", f"has {p} (is nbstripout installed? python -m nbstripout --install)"))
    if len(blob) > MAX_BYTES:
        out.append(("size", f"{len(blob) / 1e6:.1f} MB, over {MAX_BYTES / 1e6:.0f} MB"))
    if b"\0" not in blob[:8000]:
        text = blob.decode("utf-8", errors="ignore")
        for name, pat in SECRETS:
            if pat.search(text):
                out.append(("secret", f"looks like a {name}"))
    return out


def index_files(changed_only: bool) -> list[str]:
    if changed_only:
        raw = _git("diff", "--cached", "--name-only", "--diff-filter=ACMR", "-z")
    else:
        raw = _git("ls-files", "-z")
    return [p for p in raw.decode("utf-8").split("\0") if p]


def read_index(paths: list[str]) -> dict[str, bytes]:
    """The staged content of each path, through git cat-file --batch (filters such as nbstripout already applied)."""
    if not paths:
        return {}
    req = "".join(f":{p}\n" for p in paths).encode("utf-8")
    raw = _git("cat-file", "--batch", input=req)
    out, i = {}, 0
    for p in paths:
        nl = raw.index(b"\n", i)
        head = raw[i:nl].split()
        if len(head) < 3 or head[1] == b"missing":      # e.g. a submodule or a deleted path
            i = nl + 1
            continue
        size = int(head[2])
        out[p] = raw[nl + 1: nl + 1 + size]
        i = nl + 1 + size + 1
    return out


def run(changed_only: bool) -> list[tuple[str, str, str]]:
    files = index_files(changed_only)
    blobs = read_index(files)
    return [(p, rule, detail) for p in files if p in blobs for rule, detail in check(p, blobs[p])]


def install_hook() -> Path:
    hooks = Path(_git("rev-parse", "--git-path", "hooks").decode().strip())
    hooks = hooks if hooks.is_absolute() else REPO / hooks
    hooks.mkdir(parents=True, exist_ok=True)
    hook = hooks / "pre-commit"
    py = Path(sys.executable).as_posix()
    hook.write_text("#!/bin/sh\n# installed by tools/data_guard.py --install-hook\n"
                    f'exec "{py}" tools/data_guard.py --staged\n', encoding="utf-8", newline="\n")
    hook.chmod(0o755)
    return hook


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--staged", action="store_true", help="files the next commit adds or changes")
    g.add_argument("--all", action="store_true", help="every tracked file")
    g.add_argument("--install-hook", action="store_true", help="run --staged before every commit here")
    a = ap.parse_args(argv)
    if a.install_hook:
        print(f"pre-commit hook written: {install_hook()}")
        return 0
    problems = run(changed_only=a.staged)
    scope = "staged files" if a.staged else "tracked files"
    if not problems:
        print(f"data guard: {scope} OK")
        return 0
    print(f"data guard: {len(problems)} problem(s) in the {scope}; nothing with these may go to this public repo.")
    for p, rule, detail in problems:
        print(f"  [{rule}] {p}: {detail}")
    if a.staged:
        print("Unstage with: git restore --staged <file>   (and check .gitignore covers it)")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
