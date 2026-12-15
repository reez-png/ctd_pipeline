"""The SUNCAT control panel: one page in JupyterLab for the people around a cruise's data.

    Open processing_scripts/notebook/SUNCAT_control_panel.ipynb (Start-SUNCAT.ps1 opens it) and run its one cell.

Three views, over the same list of steps (suncat.catalog) and the same status rules as tools/suncat_status.py:
- Results (supervisors): where each cruise stands, the decisions on record, the products and the figures.
- Run (technicians): run a step that is safe to rerun, after a confirmation that says what it rewrites; the
  outputs it replaces are copied first and compared with the new ones afterwards. Hold a step, release it, or
  mark it current, each with a reason that is kept. Sea-Bird processing is not run from here (it needs the Sea-Bird
  software and a person at the controls), and the calibration and other decisions are shown, not changed: they
  are set with their own tools by the person responsible.
- Learn (students): what every step does, what it reads and writes, and what the decisions mean.

The widgets are thin: the work is done by the functions here that take no widgets (snapshot, compare_outputs,
run_step, products), which the tests call directly.
"""
from __future__ import annotations

import hashlib
import html
import os
import shutil
import subprocess
import sys
import threading
import time
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable

from suncat import catalog, run_record

REPO = Path(__file__).resolve().parents[2]
SNAPSHOTS = Path("_audit") / "panel_before"
LOCK = Path("_audit") / "panel_run.lock"
SNAPSHOT_LIMIT_BYTES = 500 * 1024 * 1024        # larger output sets are run without a copy, and the panel says so
SNAPSHOTS_KEPT = 3                               # per step; older copies are deleted
COMPARABLE = {".csv", ".cnv", ".txt"}

COLOURS = {catalog.DONE: "#2e7d32", catalog.STALE: "#c62828", catalog.READY: "#1565c0",
           catalog.WAITING: "#757575", catalog.NOT_YET: "#9e9e9e", catalog.HELD: "#ef6c00"}


def _pp():
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    import project_paths as pp
    return pp


# ---------------------------------------------------------------------------------------------------------------
# Work without widgets
# ---------------------------------------------------------------------------------------------------------------


def cruises() -> list[str]:
    """Cruise folders with data (an L0 to L3 folder), not the templates."""
    root = _pp().project_root() / "cruises"
    if not root.is_dir():
        return []
    return sorted(p.name for p in root.iterdir()
                  if p.is_dir() and not p.name.startswith("_") and any((p / lv).is_dir() for lv in ("L0", "L1", "L2", "L3")))


def status(cruise: str) -> list[catalog.StepStatus]:
    pp = _pp()
    return catalog.evaluate(cruise, pp.cruise_dir(cruise), pp.product_dir)


def _sha(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _rel(p: Path, base: Path) -> str:
    try:
        return p.resolve().relative_to(base.resolve()).as_posix()
    except ValueError:
        return p.resolve().as_posix().lstrip("/").replace(":", "")


RUN_LOG, RESULT = "_panel_run.log", "_panel_result.txt"      # kept beside the copy; not outputs


def new_run_dir(cruise_dir: Path, step_id: str) -> Path:
    """A folder for one panel run, _audit/panel_before/<step>_<time>/, keeping the newest SNAPSHOTS_KEPT per step."""
    root = cruise_dir / SNAPSHOTS
    old = sorted(root.glob(f"{step_id}_2*")) if root.is_dir() else []
    for d in old[:max(len(old) - (SNAPSHOTS_KEPT - 1), 0)]:
        shutil.rmtree(d, ignore_errors=True)
    dest = root / f"{step_id}_{datetime.now():%Y%m%d_%H%M%S_%f}"
    dest.mkdir(parents=True)
    return dest


def snapshot(cruise_dir: Path, step_id: str, outputs: list[Path], dest: Path | None = None) -> Path | None:
    """Copy a step's current outputs into a run folder (paths kept relative to the cruise folder). None if there
    is nothing to copy or the set is larger than SNAPSHOT_LIMIT_BYTES."""
    if not outputs or sum(p.stat().st_size for p in outputs) > SNAPSHOT_LIMIT_BYTES:
        return None
    dest = dest or new_run_dir(cruise_dir, step_id)
    for p in outputs:
        target = dest / _rel(p, cruise_dir)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, target)
    return dest


@dataclass
class FileChange:
    file: str
    change: str          # "unchanged", "changed", "new", "removed"
    detail: str = ""


def compare_outputs(cruise_dir: Path, before: Path, after: list[Path]) -> list[FileChange]:
    """Each output before and after a run: identical bytes, changed (with what moved, for tables), new or removed."""
    if str(REPO / "tools") not in sys.path:
        sys.path.insert(0, str(REPO / "tools"))
    import compare_products as cp

    old = {p.relative_to(before).as_posix(): p for p in before.rglob("*")
           if p.is_file() and not p.name.startswith("_panel_")}
    new = {_rel(p, cruise_dir): p for p in after}
    out = []
    for k in sorted(set(old) | set(new)):
        if k not in new:
            out.append(FileChange(k, "removed"))
        elif k not in old:
            out.append(FileChange(k, "new"))
        elif _sha(old[k]) == _sha(new[k]):
            out.append(FileChange(k, "unchanged"))
        elif Path(k).suffix.lower() in COMPARABLE:
            try:
                r = cp.compare(old[k], new[k])
                bits = [f"rows {r['n_before']} to {r['n_after']}"] if r["n_before"] != r["n_after"] else []
                bits += [f"{c}: {n} value(s) moved" + ("" if d != d else f", largest {d:.4g}")
                         for c, n, d, _ in r["moved"][:6]]
                if len(r["moved"]) > 6:
                    bits.append(f"{len(r['moved']) - 6} more column(s)")
                bits += [f"new column {c}" for c in r["new_cols"]] + [f"column gone {c}" for c in r["gone_cols"]]
                out.append(FileChange(k, "changed", "; ".join(bits) or "same values, different bytes"))
            except Exception as exc:          # unreadable as a table: say the bytes differ
                out.append(FileChange(k, "changed", f"bytes differ ({type(exc).__name__})"))
        else:
            out.append(FileChange(k, "changed", "bytes differ"))
    return out


def command(step: catalog.Step, cruise: str) -> list[str]:
    """The argument list the panel runs for a step (the same as step.command(), with this Python)."""
    runner = str(REPO / step.runner)
    if step.how == "notebook":
        return [sys.executable, str(REPO / "tools" / "run_notebook.py"), runner, "--set", f"CRUISE_ID={cruise}"]
    if step.how == "script":
        return [sys.executable, runner, cruise]
    raise ValueError(f"{step.title} is run by hand from a terminal, not from the panel")


class Busy(RuntimeError):
    pass


def run_step(step: catalog.Step, cruise: str, cruise_dir: Path, on_line: Callable[[str], None] = print) -> int:
    """Run one step to completion, streaming its output; a lock file stops two panels running on one cruise at
    once. A script step that succeeds and wrote at least one of its outputs is written to the run record here
    (notebooks are recorded by run_notebook.py, under the same rule). Returns the exit code."""
    if not step.rerun_safe:
        raise ValueError(f"{step.title} is not run from the panel")
    lock = cruise_dir / LOCK
    lock.parent.mkdir(parents=True, exist_ok=True)
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        raise Busy(f"another run is in progress ({lock.read_text(encoding='utf-8', errors='replace').strip()}); "
                   f"if none is, delete {lock}") from None
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        f.write(f"{step.id} since {datetime.now():%d %b %H:%M}, pid {os.getpid()}")
    started = time.time()
    try:
        env = {**os.environ, "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8"}
        proc = subprocess.Popen(command(step, cruise), cwd=str(REPO), env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace", bufsize=1)
        assert proc.stdout is not None
        for line in proc.stdout:
            on_line(line)
        code = proc.wait()
        if code == 0 and step.how == "script":
            pp = _pp()
            outputs = [p for f in step.makes for p in f.resolve(cruise, cruise_dir, pp.product_dir)]
            if run_record.wrote_outputs(outputs, started):
                run_record.record(cruise_dir, step.id, catalog.step_inputs(step, cruise, cruise_dir, pp.product_dir),
                                  how=run_record.RUN, repo=REPO)
            else:
                on_line(f"\n(panel) {step.title} wrote none of its output files, so it is not recorded as run.\n")
        return code
    finally:
        lock.unlink(missing_ok=True)


SEABIRD_STAGES = ("ctd_filter", "ctd_align", "ctd_celltm", "ctd_section", "ctd_loopedit", "ctd_derived")


def products(cruise: str) -> list[tuple[str, str, int, str]]:
    """(product key, folder relative to the cruise, file count, newest file time) for each product folder. The
    intermediate Sea-Bird stage folders are given as one row."""
    pp = _pp()
    cdir = pp.cruise_dir(cruise)
    out, seen = [], set()
    stages = [pp.product_dir(cruise, k) for k in SEABIRD_STAGES]
    stage_files = [f for d in stages if d.is_dir() for f in d.iterdir() if f.is_file() and f.name != ".gitkeep"]
    for key, *_ in pp.PRODUCTS:
        if key in SEABIRD_STAGES:
            if key == SEABIRD_STAGES[0] and stage_files:
                n_dirs = sum(1 for d in stages if d.is_dir())
                newest = max(f.stat().st_mtime for f in stage_files)
                out.append(("Sea-Bird stages", f"{_rel(stages[0].parent, cdir)}/ ({n_dirs} stage folders)",
                            len(stage_files), datetime.fromtimestamp(newest).strftime("%d %b %Y %H:%M")))
            continue
        d = pp.product_dir(cruise, key)
        if not d.is_dir():
            continue
        files = [p for p in d.iterdir() if p.is_file() and p.name != ".gitkeep"]
        rel = _rel(d, cdir)
        if not files or (rel, len(files)) in seen:
            continue
        seen.add((rel, len(files)))
        newest = max(p.stat().st_mtime for p in files)
        out.append((key, rel, len(files), datetime.fromtimestamp(newest).strftime("%d %b %Y %H:%M")))
    return out


def figures(cruise: str) -> list[Path]:
    cdir = _pp().cruise_dir(cruise)
    skip = {"_audit", "_sbe_work"}
    return sorted(p for p in cdir.rglob("*.png") if not skip & set(p.relative_to(cdir).parts))


# ---------------------------------------------------------------------------------------------------------------
# HTML pieces (plain strings, so they can be tested and reused)
# ---------------------------------------------------------------------------------------------------------------

e = html.escape
CSS = """<style>
.sc-table{border-collapse:collapse;font-size:13px;margin:4px 0 12px 0}
.sc-table td,.sc-table th{padding:3px 10px;border-bottom:1px solid #ddd;text-align:left;vertical-align:top;line-height:1.35}
.sc-dec td:nth-child(1){width:14%} .sc-dec td:nth-child(2){width:40%} .sc-dec td:nth-child(3){width:46%}
.sc-dec{width:100%;table-layout:fixed}
.sc-chip{display:inline-block;padding:1px 8px;border-radius:9px;color:#fff;font-size:12px;white-space:nowrap}
.sc-group{font-weight:600;padding-top:10px !important}
.sc-note{color:#555;font-size:12px}
</style>"""


def chip(st: catalog.StepStatus) -> str:
    return f'<span class="sc-chip" style="background:{COLOURS[st.state]}">{e(catalog.label(st))}</span>'


def status_table(sts: list[catalog.StepStatus]) -> str:
    rows, group = [], None
    for st in sts:
        if st.step.group != group:
            group = st.step.group
            rows.append(f'<tr><td class="sc-group" colspan="3">{e(group)}</td></tr>')
        rows.append(f"<tr><td>{e(st.step.title)}</td><td>{chip(st)}</td><td>{e(st.detail)}</td></tr>")
    return CSS + '<table class="sc-table">' + "".join(rows) + "</table>"


def summary_line(sts: list[catalog.StepStatus]) -> str:
    counts: dict[str, int] = {}
    for st in sts:
        counts[catalog.label(st)] = counts.get(catalog.label(st), 0) + 1
    order = ["done", "OUT OF DATE", "out of date?", "ready", "held", "waiting", "not yet"]
    return ", ".join(f"{counts[k]} {k}" for k in order if k in counts)


def decision_value(cruise_dir: Path, d: catalog.Decision) -> str:
    if str(REPO / "tools") not in sys.path:
        sys.path.insert(0, str(REPO / "tools"))
    import suncat_status
    return suncat_status._decision_summary(cruise_dir, d)


def decisions_table(cruise_dir: Path) -> str:
    rows = [f"<tr><td>{e(d.title)}</td><td>{e(decision_value(cruise_dir, d))}</td>"
            f'<td class="sc-note">{e(d.meaning)}<br>file: {e(d.file)}; set with {e(d.tool)}</td></tr>'
            for d in catalog.DECISIONS]
    return CSS + '<table class="sc-table sc-dec"><tr><th>Decision</th><th>On record</th><th>What it is</th></tr>' \
        + "".join(rows) + "</table>"


def changes_table(changes: list[FileChange]) -> str:
    n = {k: sum(1 for c in changes if c.change == k) for k in ("unchanged", "changed", "new", "removed")}
    head = ", ".join(f"{v} {k}" for k, v in n.items() if v) or "no output files"
    shown = [c for c in changes if c.change != "unchanged"]
    rows = "".join(f"<tr><td>{e(c.file)}</td><td>{e(c.change)}</td><td>{e(c.detail)}</td></tr>" for c in shown)
    body = f'<table class="sc-table">{rows}</table>' if shown else "<p>Every output is byte for byte as before.</p>"
    return CSS + f"<p><b>Compared with before:</b> {e(head)}</p>" + body


def changes_text(cruise_dir: Path, before: Path, changes: list[FileChange], cell_limit: int = 60) -> str:
    """The comparison as plain text, with the changed cells of each changed table (tools/compare_table.py)."""
    if str(REPO / "tools") not in sys.path:
        sys.path.insert(0, str(REPO / "tools"))
    import compare_table
    n = {k: sum(1 for c in changes if c.change == k) for k in ("unchanged", "changed", "new", "removed")}
    lines = ["Compared with before: " + (", ".join(f"{v} {k}" for k, v in n.items() if v) or "no output files")]
    lines += [f"  {c.change} | {c.file} | {c.detail}" for c in changes if c.change != "unchanged"]
    for c in changes:
        if c.change == "changed" and Path(c.file).suffix.lower() in (".csv", ".cnv"):
            try:
                lines.append(compare_table.report(before / c.file, cruise_dir / c.file, limit=cell_limit))
            except Exception as exc:
                lines.append(f"  (cells of {c.file} not compared: {type(exc).__name__})")
    return "\n".join(lines)


def last_run(cruise_dir: Path, step_id: str) -> tuple[Path, list[str]] | None:
    """The newest panel run of a step that saved a result: its folder and the result's lines."""
    root = cruise_dir / SNAPSHOTS
    runs = sorted(d for d in root.glob(f"{step_id}_2*") if (d / RESULT).is_file()) if root.is_dir() else []
    if not runs:
        return None
    return runs[-1], (runs[-1] / RESULT).read_text(encoding="utf-8", errors="replace").splitlines()


def learn_html() -> str:
    parts = [CSS, """<p>The pipeline turns a cruise's raw instrument files into checked, calibrated products, in levels:
<b>L0</b> raw files as they came off the instruments (never changed); <b>L1</b> converted and first checks;
<b>L2</b> cleaned and merged; <b>L3</b> calibrated, binned products. Each step reads files that earlier steps wrote,
so the order matters. Where a step needs a person's judgement (a calibration, a clock offset) the answer is written
down as a <i>decision</i>, with its reason, and the steps read it from there.</p>"""]
    group = None
    for s in catalog.STEPS:
        if s.group != group:
            if group is not None:
                parts.append("</table>")
            group = s.group
            parts.append(f"<h4>{e(group)}</h4><table class='sc-table'>")
        reads = "; ".join(f.label for f in s.needs + s.needs_one_of) or "nothing"
        maybe = "; ".join(f.label for f in s.optional)
        writes = "; ".join(f.label for f in s.makes) or "figures and notes"
        dec = next((d.title for d in catalog.DECISIONS if d.id == s.decision), "")
        extra = (f"<br><i>May be missing by design:</i> {e(maybe)}" if maybe else "") + \
                (f"<br><i>Informs the decision:</i> {e(dec)}" if dec else "") + \
                ("" if s.rerun_safe else f"<br><i>Run by a person, not from the panel:</i> {e(s.manual)}")
        parts.append(f"<tr><td><b>{e(s.title)}</b></td><td>{e(s.purpose)}<br><i>Reads:</i> {e(reads)}"
                     f"<br><i>Writes:</i> {e(writes)}{extra}<br><code>{e(s.command('<CRUISE>'))}</code></td></tr>")
    parts.append("</table><h4>Decisions</h4><table class='sc-table'>")
    parts += [f"<tr><td><b>{e(d.title)}</b></td><td>{e(d.meaning)}<br><i>Kept in</i> {e(d.file)}; "
              f"<i>set with</i> {e(d.tool)}</td></tr>" for d in catalog.DECISIONS]
    parts.append("</table>")
    return "".join(parts)


# ---------------------------------------------------------------------------------------------------------------
# The widgets
# ---------------------------------------------------------------------------------------------------------------


class Panel:
    def __init__(self):
        import ipywidgets as w
        self.w = w
        names = cruises()
        self.cruise = w.Dropdown(options=names, value=names[-1] if names else None, description="Cruise")
        self.view = w.ToggleButtons(options=["Results", "Run", "Learn"], value="Results")
        self.refresh = w.Button(description="Refresh", icon="refresh")
        self.body = w.VBox()
        self.cruise.observe(lambda _c: self.draw(), names="value")
        self.view.observe(lambda _c: self.draw(), names="value")
        self.refresh.on_click(lambda _b: self.draw())
        self.running = False
        self.widget = w.VBox([w.HBox([self.view, self.cruise, self.refresh]), self.body])
        self.draw()

    # --- views ---
    def draw(self):
        w = self.w
        if self.view.value == "Learn":
            self.body.children = [w.HTML(learn_html())]
            return
        if not self.cruise.value:
            self.body.children = [w.HTML("<p>No cruise folders with data under cruises/.</p>")]
            return
        self.body.children = [self.results()] if self.view.value == "Results" else [self.run_view()]

    def results(self):
        w, c = self.w, self.cruise.value
        cdir = _pp().cruise_dir(c)
        sts = status(c)
        nxt = catalog.next_step(sts)
        top = f"<h3>{e(c)}</h3><p>{e(summary_line(sts))}." + \
              (f" Next: <b>{e(nxt.step.title)}</b> ({e(catalog.label(nxt))}).</p>" if nxt else
               " Nothing to run: every step is done, held, or waiting for an input.</p>")
        prod = "".join(f"<tr><td>{e(k)}</td><td>{e(r)}</td><td>{n}</td><td>{e(t)}</td></tr>"
                       for k, r, n, t in products(c))
        figs = figures(c)
        pick = w.Dropdown(options=[(_rel(p, cdir), p) for p in figs], description="Figure",
                          layout=w.Layout(width="90%"))
        img = w.Image(format="png", layout=w.Layout(max_width="100%"))

        def show(_c=None):
            if pick.value:
                img.value = Path(pick.value).read_bytes()
        pick.observe(show, names="value")
        show()
        figure_box = [pick, img] if figs else [w.HTML("<p>No figures yet.</p>")]
        return w.VBox([w.HTML(top + "<h4>Steps</h4>" + status_table(sts)),
                       w.HTML("<h4>Decisions on record</h4>" + decisions_table(cdir)),
                       w.HTML(CSS + "<h4>Products</h4><table class='sc-table'><tr><th>Product</th><th>Folder</th>"
                              "<th>Files</th><th>Newest</th></tr>" + prod + "</table>"),
                       w.HTML("<h4>Figures</h4>"), *figure_box])

    def run_view(self):
        w, c = self.w, self.cruise.value
        pp = _pp()
        cdir = pp.cruise_dir(c)
        sts = {st.step.id: st for st in status(c)}
        safe = [s for s in catalog.STEPS if s.rerun_safe]
        nxt = catalog.next_step(list(sts.values()))
        pick = w.Dropdown(options=[(f"{s.title}   [{catalog.label(sts[s.id])}]", s.id) for s in safe],
                          value=nxt.step.id if nxt and nxt.step.rerun_safe else safe[0].id,
                          description="Step", layout=w.Layout(width="70%"))
        info = w.HTML()
        keep = w.Checkbox(value=True, description="Copy the current outputs first and compare after the run",
                          layout=w.Layout(width="auto"))
        go = w.Button(description="Run", button_style="primary", icon="play")
        confirm = w.Button(description="Confirm: run it", button_style="danger", layout=w.Layout(display="none"))
        cancel = w.Button(description="Cancel", layout=w.Layout(display="none"))
        msg = w.HTML()
        log = w.Output(layout=w.Layout(max_height="320px", overflow="auto", border="1px solid #ddd"))
        result = w.HTML()
        reason = w.Text(placeholder="the reason, kept with the decision (required)", description="Reason",
                        layout=w.Layout(width="70%"))
        hold = w.Button(description="Hold")
        release = w.Button(description="Release")
        mark = w.Button(description="Mark current")
        decided = w.HTML()

        def current():
            return sts[pick.value]

        def describe(_c=None):
            st = current()
            s = st.step
            info.value = (CSS + f"<p>{e(s.purpose)}</p><p>{chip(st)} {e(st.detail)}</p>"
                          f"<p class='sc-note'>{len(st.inputs)} input file(s), {len(st.outputs)} output file(s). "
                          f"Runs: <code>{e(s.command(c))}</code></p>")
            prev = last_run(cdir, s.id)
            if prev:
                folder, lines = prev
                info.value += ("<p class='sc-note'><b>Last run from the panel:</b> " + e(" ".join(lines[1:3]))
                               + (f"<br>{e(lines[3])}" if len(lines) > 3 else "")
                               + f"<br>Full result: {e(_rel(folder / RESULT, cdir))}</p>")
            blocked = st.state in (catalog.WAITING, catalog.NOT_YET, catalog.HELD) or self.running
            go.disabled = blocked
            go.description = "Run again" if st.state == catalog.DONE else "Run"
            msg.value = (f"<p class='sc-note'>Not runnable now: {e(st.detail)}"
                         + (" (release it below first)" if st.state == catalog.HELD else "") + "</p>") \
                if blocked and not self.running else ""
            hold.disabled = st.state == catalog.HELD or not reason.value.strip()
            release.disabled = st.state != catalog.HELD
            mark.disabled = not (st.outputs and reason.value.strip()) or st.state == catalog.HELD
            confirm.layout.display = cancel.layout.display = "none"

        def ask(_b):
            st = current()
            folders = sorted({_rel(p.parent, cdir) for p in st.outputs})
            what = (f"rewrites {len(st.outputs)} file(s) in {e(', '.join(folders))}" if st.outputs
                    else "writes its outputs for the first time (nothing is replaced)")
            msg.value = f"<p>This runs <b>{e(st.step.title)}</b> on <b>{e(c)}</b> and {what}.</p>"
            confirm.layout.display = cancel.layout.display = "inline-flex"

        def start(_b):
            st = current()
            confirm.layout.display = cancel.layout.display = "none"
            self.running, go.disabled = True, True
            log.clear_output()
            result.value = ""
            run_dir = new_run_dir(cdir, st.step.id)
            before = snapshot(cdir, st.step.id, st.outputs, run_dir) if keep.value else None
            if keep.value and before is None and st.outputs:
                msg.value = "<p>The outputs are too large to copy; running without a comparison.</p>"
            msg.value += f"<p>Running {e(st.step.title)} ...</p>"
            lines: list[str] = []
            t0 = datetime.now()

            def line_out(line: str) -> None:
                lines.append(line)
                log.append_stdout(line)

            def work():
                try:
                    code = run_step(st.step, c, cdir, line_out)
                    after = catalog.evaluate(c, cdir, pp.product_dir, [st.step])[0]
                    text = f"<p><b>{'Finished' if code == 0 else 'FAILED'}</b> (exit {code}).</p>"
                    saved = [f"{st.step.title} on {c}",
                             f"started {t0:%d %b %Y %H:%M}, ended {datetime.now():%H:%M}, by {run_record._user()};",
                             f"exit {code}: {'finished' if code == 0 else 'FAILED'}."]
                    if before is not None:
                        changes = compare_outputs(cdir, before, after.outputs)
                        text += changes_table(changes)
                        saved.append(changes_text(cdir, before, changes))
                    else:
                        saved.append("Not compared (no copy of the earlier outputs).")
                    text += (f"<p class='sc-note'>Saved with the run{', cell by cell' if before is not None else ''}: "
                             f"{e(_rel(run_dir / RESULT, cdir))}"
                             + (" (the earlier outputs are kept beside it)" if before is not None else "") + ".</p>")
                    (run_dir / RUN_LOG).write_text("".join(lines), encoding="utf-8")
                    (run_dir / RESULT).write_text("\n".join(saved) + "\n", encoding="utf-8")
                    result.value = text
                except Busy as exc:
                    result.value = f"<p><b>Not run:</b> {e(str(exc))}</p>"
                except Exception as exc:
                    result.value = f"<p><b>Error:</b> {e(type(exc).__name__)}: {e(str(exc))}</p>"
                finally:
                    self.running = False
                    sts.update({x.step.id: x for x in status(c)})
                    describe()
            threading.Thread(target=work, daemon=True).start()

        def decide(kind):
            def act(_b):
                st = current()
                r = reason.value.strip()
                if kind == "hold":
                    run_record.set_held(cdir, st.step.id, r)
                elif kind == "release":
                    run_record.set_held(cdir, st.step.id, None)
                else:
                    run_record.record(cdir, st.step.id, st.inputs, how=run_record.MARKED, reason=r, repo=REPO)
                decided.value = f"<p class='sc-note'>{e(kind)}: {e(st.step.title)}" + (f": {e(r)}" if r else "") + "</p>"
                reason.value = ""
                sts.update({x.step.id: x for x in status(c)})
                describe()
            return act

        pick.observe(describe, names="value")
        reason.observe(describe, names="value")
        go.on_click(ask)
        cancel.on_click(lambda _b: describe())
        confirm.on_click(start)
        hold.on_click(decide("hold"))
        release.on_click(decide("release"))
        mark.on_click(decide("mark current"))
        describe()
        note = ("<p class='sc-note'>Only steps that are safe to rerun are listed. Sea-Bird processing is run by hand "
                "(<code>step01_run_sbe_processing_v2.py</code>, dry run first). The decisions below are shown, not "
                "changed: they are set with their own tools by the person responsible.</p>")
        mark_note = ("<p class='sc-note'><b>Hold</b>: leave the step until an input arrives. <b>Mark current</b>: "
                     "record that the outputs still match their inputs (only when you know, for example a sandbox "
                     "reprocess reproduced them); otherwise run the step.</p>")
        return w.VBox([w.HTML(note), pick, info, keep, w.HBox([go, confirm, cancel]), msg, log, result,
                       w.HTML("<h4>Hold, release or mark current</h4>" + mark_note), reason,
                       w.HBox([hold, release, mark]), decided,
                       w.HTML("<h4>Decisions on record</h4>" + decisions_table(cdir))])


def show():
    """Display the panel (the notebook's one cell)."""
    from IPython.display import display
    p = Panel()
    display(p.widget)
    return p
