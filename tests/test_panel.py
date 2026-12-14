"""suncat.panel: the control panel's work without widgets (copy, compare, run, lock), and the widgets built on a
small cruise in a temporary folder."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "src"), str(REPO)]
from suncat import catalog, panel, run_record  # noqa: E402


@pytest.fixture
def cruise(tmp_path, monkeypatch):
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    c = tmp_path / "cruises" / "T1"
    (c / "L0" / "CTD").mkdir(parents=True)
    (tmp_path / "cruises" / "_TEMPLATE" / "L0").mkdir(parents=True)
    return c


def _write(p: Path, text: str) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


def test_cruises_lists_data_folders_not_templates(cruise):
    assert panel.cruises() == ["T1"]


def test_copy_then_compare_says_what_changed(cruise):
    a = _write(cruise / "L3" / "x.csv", "depth,t\n1,20.0\n2,19.5\n")
    b = _write(cruise / "L3" / "y.csv", "depth,t\n1,1\n")
    fig = _write(cruise / "L3" / "f.png", "png")
    before = panel.snapshot(cruise, "grid", [a, b, fig])
    assert before is not None and (before / "L3" / "x.csv").is_file()
    _write(a, "depth,t\n1,20.0\n2,19.0\n")
    fig.write_text("png2", encoding="utf-8")
    b.unlink()
    new = _write(cruise / "L3" / "z.csv", "depth,t\n1,1\n")
    got = {c.file: c for c in panel.compare_outputs(cruise, before, [a, fig, new])}
    assert got["L3/x.csv"].change == "changed" and "t: 1 value(s) moved" in got["L3/x.csv"].detail
    assert got["L3/f.png"].change == "changed" and got["L3/y.csv"].change == "removed"
    assert got["L3/z.csv"].change == "new"
    html = panel.changes_table(list(got.values()))
    assert "2 changed" in html and "1 new" in html and "1 removed" in html


def test_unchanged_outputs_are_said_to_be_unchanged(cruise):
    a = _write(cruise / "L3" / "x.csv", "depth,t\n1,20.0\n")
    before = panel.snapshot(cruise, "grid", [a])
    a.write_text("depth,t\n1,20.0\n", encoding="utf-8")
    ch = panel.compare_outputs(cruise, before, [a])
    assert [c.change for c in ch] == ["unchanged"] and "byte for byte" in panel.changes_table(ch)


def test_only_the_newest_copies_are_kept(cruise):
    a = _write(cruise / "L3" / "x.csv", "a\n1\n")
    for _ in range(panel.SNAPSHOTS_KEPT + 2):
        panel.snapshot(cruise, "grid", [a])
    assert len(list((cruise / panel.SNAPSHOTS).glob("grid_*"))) == panel.SNAPSHOTS_KEPT


def _script_step(tmp_path: Path, body: str) -> catalog.Step:
    script = _write(tmp_path / "fake_step.py", body)
    return catalog.Step("fake", "Fake step", "for the test", str(script), "script",
                        needs=(catalog.C("metadata/in.txt", "an input"),), makes=(catalog.C("out.txt", "out"),))


def test_run_step_streams_records_and_unlocks(cruise, tmp_path):
    _write(cruise / "metadata" / "in.txt", "1")
    step = _script_step(tmp_path, "import sys, pathlib\nprint('hello', sys.argv[1])\n"
                                  "pathlib.Path(r'%s').write_text('done')\n" % (cruise / "out.txt"))
    lines = []
    assert panel.run_step(step, "T1", cruise, lines.append) == 0
    assert "hello T1" in "".join(lines) and (cruise / "out.txt").read_text() == "done"
    assert run_record.read(cruise)["fake"]["how"] == run_record.RUN
    assert not (cruise / panel.LOCK).exists()


def test_a_failed_script_is_not_recorded_and_a_second_run_is_refused(cruise, tmp_path):
    _write(cruise / "metadata" / "in.txt", "1")
    step = _script_step(tmp_path, "raise SystemExit(3)\n")
    assert panel.run_step(step, "T1", cruise, lambda _l: None) == 3
    assert "fake" not in run_record.read(cruise)
    _write(cruise / panel.LOCK, "grid since now")
    with pytest.raises(panel.Busy):
        panel.run_step(step, "T1", cruise, lambda _l: None)


def test_seabird_is_never_run_from_the_panel(cruise):
    sbe = next(s for s in catalog.STEPS if not s.rerun_safe)
    with pytest.raises(ValueError):
        panel.run_step(sbe, "T1", cruise, lambda _l: None)


def test_learn_page_covers_every_step_and_decision():
    page = panel.learn_html()
    for s in catalog.STEPS:
        assert panel.e(s.title) in page
    for d in catalog.DECISIONS:
        assert panel.e(d.title) in page


def test_the_widgets_build_in_every_view(cruise):
    pytest.importorskip("ipywidgets")
    _write(cruise / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv", "x")
    p = panel.Panel()
    assert p.cruise.value == "T1"
    for v in ("Run", "Learn", "Results"):
        p.view.value = v
        assert p.body.children
    p.view.value = "Run"
    run = p.body.children[0]
    texts = [c for c in run.children if c.__class__.__name__ == "Text"]
    assert texts and texts[0].description == "Reason"


NB = "processing_scripts/notebook/SUNCAT_control_panel.ipynb"


def test_the_notebook_uses_the_panel():
    nb = json.loads((REPO / NB).read_text("utf-8"))
    code = [c for c in nb["cells"] if c["cell_type"] == "code"]
    assert len(code) == 1 and "from suncat.panel import show" in "".join(code[0]["source"])
    assert nb["metadata"]["kernelspec"]["name"] == "python3"


def test_the_notebook_git_sees_has_no_outputs():
    """The copy in git's index, not the working file: a notebook saved in JupyterLab keeps its outputs on disk, and
    nbstripout removes them when git reads it. This checks what would be committed."""
    import subprocess
    r = subprocess.run(["git", "-C", str(REPO), "show", f":{NB}"], capture_output=True, text=True, encoding="utf-8")
    if r.returncode != 0:
        pytest.skip("not a git checkout, or the notebook is not staged")
    nb = json.loads(r.stdout)
    code = [c for c in nb["cells"] if c["cell_type"] == "code"]
    assert all(not c.get("outputs") and c.get("execution_count") is None for c in code)
    assert "widgets" not in nb["metadata"]


def test_seabird_stage_folders_are_one_row(cruise):
    import project_paths as pp
    for k in panel.SEABIRD_STAGES:
        _write(pp.product_dir("T1", k) / "T1_CTD_01.cnv", "x")
    _write(pp.product_dir("T1", "ctd_1s") / "T1_CTD_01_1s.cnv", "x")
    rows = {r[0]: r for r in panel.products("T1")}
    assert "Sea-Bird stages" in rows and rows["Sea-Bird stages"][2] == len(panel.SEABIRD_STAGES)
    assert not set(panel.SEABIRD_STAGES) & set(rows) and "ctd_1s" in rows


def test_calibration_values_are_shown_to_four_figures(cruise):
    _write(cruise / "metadata" / "suna_calibration.json", '{"mode": "adopted", "a1": 0.8797212923846326, "a0": -0.497207096286866}')
    d = next(x for x in catalog.DECISIONS if x.id == "suna_calibration")
    v = panel.decision_value(cruise, d)
    assert "a1 0.8797" in v and "a0 -0.4972" in v and "0.87972" not in v
