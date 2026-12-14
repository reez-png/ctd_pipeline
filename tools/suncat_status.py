"""Where a cruise stands: every step's status, the decisions on record, and the next step to run.

    python tools/suncat_status.py P45_08            # the table
    python tools/suncat_status.py P45_08 --json     # the same, for the control panel
    python tools/suncat_status.py --list            # every step and what it does, no cruise needed

Reads only. The steps, their inputs and outputs are defined in suncat.catalog.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "src"), str(REPO)]

import project_paths as pp  # noqa: E402
from suncat import catalog  # noqa: E402

MARK = {catalog.DONE: "done", catalog.STALE: "OUT OF DATE", catalog.READY: "ready",
        catalog.WAITING: "waiting", catalog.NOT_YET: "not yet"}


def _decision_summary(cruise_dir: Path, d: catalog.Decision) -> str:
    f = cruise_dir / d.file
    if not f.exists():
        return "not set"
    if f.suffix == ".json":
        try:
            j = json.loads(f.read_text(encoding="utf-8"))
            bits = [f"{k} {j[k]}" for k in ("mode", "a1", "a0") if k in j]
            src = j.get("source") or j.get("reason")
            return ", ".join(bits) + (f" ({src})" if src else "")
        except (ValueError, OSError):
            return "unreadable"
    lines = [ln for ln in f.read_text(encoding="utf-8-sig", errors="replace").splitlines()
             if ln.strip() and not ln.lstrip().startswith("#")]
    return f"{max(len(lines) - 1, 0)} row(s)"


def list_steps() -> None:
    group = None
    for s in catalog.STEPS:
        if s.group != group:
            group = s.group
            print(f"\n{group}")
        print(f"  {s.title}: {s.purpose}")
        print(f"      run: {s.command('<CRUISE>')}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cruise", nargs="?")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--list", action="store_true", help="every step and what it does")
    a = ap.parse_args(argv)
    if a.list or not a.cruise:
        list_steps()
        return 0
    cdir = pp.cruise_dir(a.cruise)
    if not cdir.is_dir():
        known = sorted(p.name for p in cdir.parent.iterdir() if p.is_dir() and not p.name.startswith("_"))
        print(f"no cruise folder {cdir}; known cruises: {', '.join(known)}")
        return 2
    sts = catalog.evaluate(a.cruise, cdir, pp.product_dir)
    nxt = catalog.next_step(sts)
    decisions = [(d, _decision_summary(cdir, d)) for d in catalog.DECISIONS]
    if a.json:
        print(json.dumps({
            "cruise": a.cruise,
            "steps": [{"id": st.step.id, "title": st.step.title, "group": st.step.group, "state": st.state,
                       "detail": st.detail, "purpose": st.step.purpose, "command": st.step.command(a.cruise),
                       "runner": st.step.runner, "rerun_safe": st.step.rerun_safe, "decision": st.step.decision}
                      for st in sts],
            "decisions": [{"id": d.id, "title": d.title, "file": d.file, "tool": d.tool, "value": v}
                          for d, v in decisions],
            "next": nxt.step.id if nxt else None,
        }, indent=1))
        return 0
    print(f"{a.cruise}\n")
    w = max(len(st.step.title) for st in sts)
    group = None
    for st in sts:
        if st.step.group != group:
            group = st.step.group
            print(f"{group}")
        print(f"  {st.step.title:<{w}}  {MARK[st.state]:<11}  {st.detail}")
    print("\nDecisions on record")
    w2 = max(len(d.title) for d, _ in decisions)
    for d, v in decisions:
        print(f"  {d.title:<{w2}}  {v}   ({d.file}, set with {d.tool})")
    if nxt:
        print(f"\nNext: {nxt.step.title} ({nxt.state})\n  {nxt.step.command(a.cruise)}")
        if not nxt.step.rerun_safe:
            print("  Needs SBE Data Processing; run it from a terminal, dry run first.")
    else:
        print("\nNothing ready to run: every step is done, waiting for an input, or not applicable yet.")
    print("\nTimes are file modification times: a copied or restored folder can show as out of date when it is not.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
