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
a push, when the files are already on GitHub; it reports, and it blocks a merge into main only if main's branch
protection requires it (GitHub: Settings, Branches). Anything pushed, even to a branch deleted afterwards, must be
treated as published: anyone may have cloned or fetched it, and a pull request keeps its commits on GitHub. A
pushed token must be revoked where it was issued; removing it from the repository is not enough. So install the hook
on every computer.

It is a best-effort check, not a complete one: it knows the file types and key shapes listed below, and a data table
saved under an ordinary text name (.txt, .json) outside the cruise folders passes. To allow a new kind of file, add
its path to ALLOWED here, in a pull request where the reason is written down.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MAX_BYTES = 2 * 1024 * 1024

DATA_EXT = {
    # tables and instrument files
    ".csv", ".tsv", ".asc", ".dat", ".log", ".xlsx", ".xls", ".xlsm", ".xlsb", ".ods", ".nc", ".mat", ".hex",
    ".cnv", ".btl", ".ros", ".bl", ".hdr", ".afm", ".bin", ".sed", ".raw", ".rsk", ".odv", ".sav", ".dta", ".xml",
    ".nmea", ".gpx", ".kml", ".kmz", ".shp", ".dbf",
    # stores and archives
    ".h5", ".hdf5", ".parquet", ".feather", ".pkl", ".pickle", ".npy", ".npz", ".db", ".sqlite",
    ".zip", ".gz", ".tar", ".tgz", ".7z",
    # figures, documents, media (can show data)
    ".png", ".jpg", ".jpeg", ".gif", ".bmp", ".tif", ".tiff", ".webp", ".heic", ".svg", ".pdf",
    ".doc", ".docx", ".ppt", ".pptx", ".odt", ".rtf", ".msg", ".eml", ".mp4", ".mov", ".avi", ".wav",
}

# File names that hold keys whatever is inside them.
SECRET_FILES = (".env", ".env.*", "*.pem", "*.key", "*.p12", "*.pfx", "id_rsa*", "id_ed25519*", "id_ecdsa*", "id_dsa*",
                ".netrc", ".npmrc", ".pypirc")

# Harmless names the key-file rule would catch: public halves of key pairs, and .env templates. A template is let
# through by name only, so a real value put into one is caught only if it has one of the key shapes in SECRETS.
NOT_SECRET_FILES = ("*.pub", ".env.example", ".env.template", ".env.sample")

# Paths allowed despite the data and cruise rules. Patterns on the repo-relative path with / separators:
# "*" matches within one folder name, "**" across folders.
ALLOWED = (
    "cruises/_EXAMPLE/**",                             # synthetic example cruise, no real data
    "cruises/_TEMPLATE/**",                            # empty templates
    "cruises/*/metadata/*_TEMPLATE.csv",
    "cruises/*/metadata/*/*_TEMPLATE.csv",
    "cruises/*/metadata/suna_cast_map.csv",            # SUNA file names to cast ids, no measurements
    "cruises/*/Instrument_Calibration_Files/**",       # manufacturer calibration and configuration files
    "cruises/**/.gitkeep",                             # empty placeholders, at any depth
    "tests/fixtures/**",                               # small synthetic test inputs
    # Public since Oct 2026, before this guard existed; checked 28 Dec 2026: no cruise values, comments or images.
    # A .docx is a zip, so its text is not scanned for keys either. No other .docx is allowed.
    "docs/CTD_pipeline_v2_decisions_memo.docx",
)

SECRETS = (
    ("Anthropic API key or token", re.compile(r"sk-ant-[A-Za-z0-9_\-]{20,}")),
    ("OpenAI-style API key", re.compile(r"\bsk-(?!ant-)(?:proj-)?[A-Za-z0-9_\-]{20,}")),
    ("GitHub token", re.compile(r"\b(?:ghp|gho|ghu|ghs|ghr)_[A-Za-z0-9]{30,}")),
    ("GitHub fine-grained token", re.compile(r"github_pat_[A-Za-z0-9_]{30,}")),
    ("Google API key", re.compile(r"\bAIza[0-9A-Za-z_\-]{35}")),
    ("Slack token", re.compile(r"\bxox[abprs]-[A-Za-z0-9\-]{10,}")),
    ("Hugging Face token", re.compile(r"\bhf_[A-Za-z0-9]{30,}")),
    ("AWS access key", re.compile(r"\bAKIA[0-9A-Z]{16}\b")),
    ("private key", re.compile(r"-----BEGIN (?:[A-Z]+ )*PRIVATE KEY(?: BLOCK)?-----")),
)


def _git(*args: str, input: bytes | None = None) -> bytes:
    return subprocess.run(["git", "-C", str(REPO), *args], input=input, capture_output=True, check=True).stdout


def _glob(pat: str) -> re.Pattern:
    """A path pattern as a regex: "*" and "?" stay inside one folder name, "**" crosses folders."""
    out, i = "", 0
    while i < len(pat):
        if pat.startswith("**/", i):
            out += "(?:.*/)?"; i += 3
        elif pat.startswith("**", i):
            out += ".*"; i += 2
        elif pat[i] == "*":
            out += "[^/]*"; i += 1
        elif pat[i] == "?":
            out += "[^/]"; i += 1
        else:
            out += re.escape(pat[i]); i += 1
    return re.compile(out + r"\Z")


_ALLOWED = [_glob(p) for p in ALLOWED]
_SECRET_FILES = [_glob(p) for p in SECRET_FILES]
_NOT_SECRET_FILES = [_glob(p) for p in NOT_SECRET_FILES]


def allowed(path: str) -> bool:
    return any(r.match(path) for r in _ALLOWED)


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
        if c.get("attachments"):
            bad.append("embedded attachments (pasted images)")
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
    name = Path(path).name
    if any(r.match(name) for r in _SECRET_FILES) and not any(r.match(name) for r in _NOT_SECRET_FILES):
        out.append(("secret", "a file of this name holds keys or credentials"))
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
    """The staged content of each path, through git cat-file --batch (filters such as nbstripout already applied).
    A path whose content git cannot give is left out; run() counts it as a problem."""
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
    # A submodule (git mode 160000) points into another repository, so nothing of it can be checked here; it fails,
    # found by its mode rather than by what reading it returns. This repository has none; adding one is a deliberate
    # change that should change this rule. Any other path git cannot give fails as well.
    links = submodules()
    problems = [(p, rule, detail) for p in files if p in blobs and p not in links for rule, detail in check(p, blobs[p])]
    problems += [(p, "unread", "a submodule: its content lives in another repository and was not checked")
                 for p in files if p in links]
    problems += [(p, "unread", "git could not give its content, so it was not checked")
                 for p in files if p not in blobs and p not in links]
    return problems


def submodules() -> set[str]:
    """Paths staged as submodules (mode 160000)."""
    out = set()
    for rec in _git("ls-files", "-s", "-z").decode("utf-8").split("\0"):
        if rec.startswith("160000 "):
            out.add(rec.split("\t", 1)[1])
    return out


HOOK_MARK = "# installed by tools/data_guard.py --install-hook"


class HookExists(RuntimeError):
    pass


def install_hook(force: bool = False) -> Path:
    """Write the pre-commit hook. A hook this tool did not write is kept: refused, or with force moved aside to
    pre-commit.bak-<time>. The hook names this Python by its full path, so after moving or rebuilding .venv run
    --install-hook again (until then every commit stops, which is the safe way to fail)."""
    hooks = Path(_git("rev-parse", "--git-path", "hooks").decode().strip())
    hooks = hooks if hooks.is_absolute() else REPO / hooks
    hooks.mkdir(parents=True, exist_ok=True)
    hook = hooks / "pre-commit"
    if hook.exists() and HOOK_MARK not in hook.read_text(encoding="utf-8", errors="replace"):
        if not force:
            raise HookExists(f"{hook} exists and was not written by this tool; nothing changed. "
                             "Merge it by hand, or rerun with --force to move it to pre-commit.bak-<time>.")
        from datetime import datetime
        bak = hook.with_name(f"pre-commit.bak-{datetime.now():%Y%m%d_%H%M%S_%f}")
        while bak.exists():                              # Windows' rename refuses an existing target
            bak = bak.with_name(bak.name + "_")
        hook.rename(bak)
    py = Path(sys.executable).as_posix()
    hook.write_text(f"#!/bin/sh\n{HOOK_MARK}\n"
                    f'exec "{py}" tools/data_guard.py --staged\n', encoding="utf-8", newline="\n")
    hook.chmod(0o755)
    return hook


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--staged", action="store_true", help="files the next commit adds or changes")
    g.add_argument("--all", action="store_true", help="every tracked file")
    g.add_argument("--install-hook", action="store_true", help="run --staged before every commit here")
    ap.add_argument("--force", action="store_true", help="with --install-hook: move a hook not written here aside")
    a = ap.parse_args(argv)
    if a.install_hook:
        try:
            print(f"pre-commit hook written: {install_hook(force=a.force)}")
        except HookExists as exc:
            print(f"data guard: {exc}")
            return 1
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
