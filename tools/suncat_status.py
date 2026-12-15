"""Where a cruise stands: every step's status, the decisions on record, and the next step to run.

    python tools/suncat_status.py P45_08            # the table
    python tools/suncat_status.py P45_08 --json     # the same, for the control panel
    python tools/suncat_status.py --list            # every step and what it does, no cruise needed

    python tools/suncat_status.py P45_08 --hold grid --reason "positions and bottles not in yet"
    python tools/suncat_status.py P45_08 --release grid
    python tools/suncat_status.py P45_08 --mark-current suna_qc --reason "sandbox reprocess 12 Dec reproduced L1/SUNA"
    python tools/suncat_status.py P45_06 --forget stations      # drop a record that should not be there

The table reads only. --hold and --release write metadata/held_steps.csv; --mark-current records the step's inputs
as they are now in _audit/run_record.json, with your reason, which is shown with its status from then on. Use it
only when you know the outputs match the inputs (for example a sandbox reprocess reproduced them); otherwise rerun
the step. The steps, their inputs and outputs are defined in suncat.catalog; the record in suncat.run_record.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "src"), str(REPO)]

import project_paths as pp  # noqa: E402
from suncat import catalog, run_record  # noqa: E402

mark = catalog.label


def _decision_summary(cruise_dir: Path, d: catalog.Decision) -> str:
    f = cruise_dir / d.file
    if not f.exists():
        return "not set"
    if f.suffix == ".json":
        try:
            j = json.loads(f.read_text(encoding="utf-8"))
            bits = [f"{k} {j[k]:.4g}" if isinstance(j[k], float) else f"{k} {j[k]}"
                    for k in ("mode", "a1", "a0") if k in j]                  # the file keeps full precision
            src = j.get("source") or j.get("reason")
            return ", ".join(bits) + (f" ({src})" if src else "")
        except (ValueError, OSError):
            return "unreadable"
    lines = [ln for ln in f.read_text(encoding="utf-8-sig", errors="replace").splitlines()
             if ln.strip() and not ln.lstrip().startswith("#")]
    text = f"{max(len(lines) - 1, 0)} row(s)"
    if d.filled:
        import csv
        rows = list(csv.DictReader(lines))
        n = sum(1 for r in rows if str(r.get(d.filled) or "").strip() not in ("", "nan", "NaN"))
        text += f", {n} with {d.filled}"
    return text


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
    ap.add_argument("--hold", metavar="STEP", help="hold a step (needs --reason)")
    ap.add_argument("--release", metavar="STEP", help="release a held step")
    ap.add_argument("--mark-current", metavar="STEP", help="record a step's inputs as current (needs --reason)")
    ap.add_argument("--forget", metavar="STEP", help="drop a step's run record (back to file times)")
    ap.add_argument("--reason", default="")
    a = ap.parse_args(argv)
    if a.list or not a.cruise:
        list_steps()
        return 0
    cdir = pp.cruise_dir(a.cruise)
    if not cdir.is_dir():
        known = sorted(p.name for p in cdir.parent.iterdir() if p.is_dir() and not p.name.startswith("_"))
        print(f"no cruise folder {cdir}; known cruises: {', '.join(known)}")
        return 2
    ids = {s.id: s for s in catalog.STEPS}
    for sid in (a.hold, a.release, a.mark_current, a.forget):
        if sid and sid not in ids:
            print(f"unknown step {sid!r}; steps: {', '.join(ids)}")
            return 2
    if (a.hold or a.mark_current) and not a.reason.strip():
        print("--hold and --mark-current need --reason \"...\" (it is kept and shown with the status)")
        return 2
    say = (lambda *x: print(*x, file=sys.stderr)) if a.json else print     # keep --json output pure JSON
    if a.hold:
        run_record.set_held(cdir, a.hold, a.reason)
        say(f"held {a.hold}: {a.reason}\n")
    if a.release:
        run_record.set_held(cdir, a.release, None)
        say(f"released {a.release}\n")
    if a.forget:
        gone = run_record.forget(cdir, a.forget)
        say(f"forgot the run record of {a.forget}\n" if gone else f"{a.forget} had no run record\n")
    if a.mark_current:
        s = ids[a.mark_current]
        before = {st.step.id: st for st in catalog.evaluate(a.cruise, cdir, pp.product_dir, [s])}[s.id]
        if before.state not in (catalog.DONE, catalog.STALE):
            print(f"{s.title} is {before.state}; only a step with outputs can be marked current")
            return 2
        inputs = catalog.step_inputs(s, a.cruise, cdir, pp.product_dir)
        run_record.record(cdir, s.id, inputs, how=run_record.MARKED, reason=a.reason, repo=REPO)
        say(f"marked {s.id} current: {len(inputs)} input file(s) recorded, reason: {a.reason}\n")
    sts = catalog.evaluate(a.cruise, cdir, pp.product_dir)
    nxt = catalog.next_step(sts)
    decisions = [(d, _decision_summary(cdir, d)) for d in catalog.DECISIONS]
    if a.json:
        print(json.dumps({
            "cruise": a.cruise,
            "steps": [{"id": st.step.id, "title": st.step.title, "group": st.step.group, "state": st.state,
                       "detail": st.detail, "purpose": st.step.purpose, "command": st.step.command(a.cruise),
                       "runner": st.step.runner, "rerun_safe": st.step.rerun_safe, "decision": st.step.decision,
                       "basis": st.basis, "record": st.record}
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
        print(f"  {st.step.title:<{w}}  {mark(st):<12}  {st.detail}")
    print("\nDecisions on record")
    w2 = max(len(d.title) for d, _ in decisions)
    for d, v in decisions:
        print(f"  {d.title:<{w2}}  {v}   ({d.file}, set with {d.tool})")
    if nxt:
        print(f"\nNext: {nxt.step.title} ({mark(nxt)})\n  {nxt.step.command(a.cruise)}")
        if nxt.basis == catalog.FILE_TIMES:
            print("  Only file times say so. If you know the outputs still match (a sandbox reprocess reproduced\n"
                  f"  them), record that instead: --mark-current {nxt.step.id} --reason \"...\"")
        if not nxt.step.rerun_safe:
            print(f"  {nxt.step.manual}")
    else:
        print("\nNothing ready to run: every step is done, held, waiting for an input, or not applicable yet.")
    if any(st.basis == catalog.FILE_TIMES for st in sts):
        print("\n'out of date?' is judged by file times alone (no run record yet): an input rewritten with the same\n"
              "content looks newer. Steps run with tools/run_notebook.py are recorded by content from now on.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
