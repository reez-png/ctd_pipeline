"""What each step last ran on, by content, so "out of date" can mean the inputs changed and not just their file times.

A Sea-Bird rerun rewrites every .cnv with new file times and, usually, the same bytes; a copied or restored folder
gets new times too. File times alone then call steps out of date that would reproduce exactly. This module keeps,
per cruise, a record of the inputs each step last ran on (size, modification time and SHA-256 of every file), in
`cruises/<CRUISE>/_audit/run_record.json` (git-ignored, like the rest of `_audit`).

Entries are written two ways:
- `run`: tools/run_notebook.py, after a step's notebook finished without error.
- `marked current`: by a person, with a reason (tools/suncat_status.py --mark-current), for outputs already known to
  match their inputs, for example after a sandbox reprocess reproduced them. The reason is shown with the status
  from then on, so the claim stays visible and attributable.

Steps can also be held, with a reason, in `metadata/held_steps.csv` (step,reason,since,by): a held step is shown as
held and never offered as the next step, for work deliberately left until an input arrives.

What the record does not see: changes to the code. A step whose notebook changed is not called out of date.
"""
from __future__ import annotations

import csv
import getpass
import hashlib
import json
import os
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Iterable

RECORD = Path("_audit") / "run_record.json"
HELD = Path("metadata") / "held_steps.csv"
RUN, MARKED = "run", "marked current"


def _rel(p: Path, cruise_dir: Path) -> str:
    try:
        return p.resolve().relative_to(cruise_dir.resolve()).as_posix()
    except ValueError:
        return p.resolve().as_posix()


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _code_rev(repo: Path | None) -> str:
    if repo is None:
        return ""
    try:
        r = subprocess.run(["git", "-C", str(repo), "rev-parse", "--short", "HEAD"], capture_output=True,
                           text=True, timeout=10)
        return r.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def read(cruise_dir: Path) -> dict:
    f = cruise_dir / RECORD
    if not f.is_file():
        return {}
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        return {}


def _user() -> str:
    try:
        return getpass.getuser()
    except Exception:            # no login name in some service contexts
        return ""


def record(cruise_dir: Path, step_id: str, inputs: Iterable[Path], how: str = RUN, reason: str = "",
           repo: Path | None = None) -> dict:
    """Write (or replace) the entry for one step: the inputs as they are now."""
    if how == MARKED and not reason.strip():
        raise ValueError("marking a step current needs a reason")
    files = {}
    for p in sorted(set(inputs)):
        st = p.stat()
        files[_rel(p, cruise_dir)] = [st.st_size, st.st_mtime_ns, _sha256(p)]
    entry = {"when": datetime.now().isoformat(timespec="seconds"), "how": how, "reason": reason.strip(),
             "by": _user(), "code": _code_rev(repo), "inputs": files}
    data = read(cruise_dir)
    data[step_id] = entry
    f = cruise_dir / RECORD
    f.parent.mkdir(parents=True, exist_ok=True)
    tmp = f.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1), encoding="utf-8")
    os.replace(tmp, f)
    return entry


def forget(cruise_dir: Path, step_id: str) -> bool:
    """Drop one step's entry, so its status goes back to file times. True if there was one."""
    data = read(cruise_dir)
    if step_id not in data:
        return False
    del data[step_id]
    f = cruise_dir / RECORD
    tmp = f.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1), encoding="utf-8")
    os.replace(tmp, f)
    return True


def wrote_outputs(outputs: Iterable[Path], since: float) -> bool:
    """True if any output file was written at or after `since` (a run's start, as time.time()). A run that wrote
    nothing (a dry run, or a step that skipped itself) is not a run of the step and must not be recorded as one."""
    return any(p.is_file() and p.stat().st_mtime >= since - 2 for p in outputs)


@dataclass
class Comparison:
    entry: dict
    changed: list[str]          # inputs whose contents differ, plus inputs added or removed since

    @property
    def when(self) -> str:
        try:
            return datetime.fromisoformat(self.entry["when"]).strftime("%d %b %Y")
        except (KeyError, ValueError):
            return "?"

    def describe(self) -> str:
        s = f"{self.entry.get('how', RUN)} {self.when}"
        if self.entry.get("how") == MARKED and self.entry.get("by"):
            s += f" by {self.entry['by']}"
        return s + (f": {self.entry['reason']}" if self.entry.get("reason") else "")


def compare(cruise_dir: Path, step_id: str, inputs: Iterable[Path]) -> Comparison | None:
    """None if the step has no entry; otherwise which inputs changed since it. A file whose size and modification
    time match the entry is taken as unchanged without reading it; any other is hashed."""
    entry = read(cruise_dir).get(step_id)
    if not entry:
        return None
    old = entry.get("inputs", {})
    now = {_rel(p, cruise_dir): p for p in inputs}
    changed = sorted(k for k in old if k not in now)
    for k, p in now.items():
        if k not in old:
            changed.append(k)
            continue
        size, mtime, sha = old[k]
        st = p.stat()
        if st.st_size == size and st.st_mtime_ns == mtime:
            continue
        if st.st_size != size or _sha256(p) != sha:
            changed.append(k)
    return Comparison(entry, sorted(set(changed)))


def held(cruise_dir: Path) -> dict[str, tuple[str, str, str]]:
    """{step id: (reason, since, by)} from metadata/held_steps.csv."""
    f = cruise_dir / HELD
    if not f.is_file():
        return {}
    out = {}
    with f.open(encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(ln for ln in fh if not ln.lstrip().startswith("#")):
            sid = (row.get("step") or "").strip()
            if sid:
                out[sid] = ((row.get("reason") or "").strip(), (row.get("since") or "").strip(),
                            (row.get("by") or "").strip())
    return out


def set_held(cruise_dir: Path, step_id: str, reason: str | None) -> None:
    """Hold a step with a reason, or release it (reason None)."""
    cur = held(cruise_dir)
    if reason is None:
        cur.pop(step_id, None)
    else:
        if not reason.strip():
            raise ValueError("holding a step needs a reason")
        cur[step_id] = (reason.strip(), datetime.now().strftime("%Y-%m-%d"), _user())
    f = cruise_dir / HELD
    f.parent.mkdir(parents=True, exist_ok=True)
    with f.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["step", "reason", "since", "by"])
        for sid, (r, since, by) in cur.items():
            w.writerow([sid, r, since, by])
