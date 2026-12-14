"""suncat.catalog and tools/suncat_status.py: the list of what the pipeline can do, and each step's status.

The catalogue must stay complete and true: every runner exists, every product key is one project_paths knows,
and every cruise notebook in the repo is either in it or deliberately left out (the QC-layer diagnostics). The
status rules are checked on a small cruise built in a temporary folder."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "src"), str(REPO)]
import project_paths as pp  # noqa: E402
from suncat import catalog  # noqa: E402

# Notebooks that are not steps of a cruise's chain: the CTD QC layer, cross-cruise comparisons, analyses.
NOT_STEPS = {"step00a_filter_qa", "step00b_qc_filter_loopedit", "step00c_align_qa", "step00d_stage_change_audit",
             "step00d_stage_change_audit_P45_07", "step00e_soak_comparison", "soak_quality_analysis",
             "step02c_cruise_hysteresis_comparison",
             "SUNCAT_control_panel"}


def test_every_runner_exists_and_every_product_is_known():
    keys = {k for k, *_ in pp.PRODUCTS}
    for s in catalog.STEPS:
        assert (REPO / s.runner).is_file(), s.runner
        for f in s.needs + s.optional + s.makes + s.needs_one_of:
            assert f.product is None or f.product in keys, (s.id, f.product)
    assert len({s.id for s in catalog.STEPS}) == len(catalog.STEPS)


def test_every_cruise_notebook_is_in_the_catalogue_or_deliberately_not():
    listed = {Path(s.runner).stem for s in catalog.STEPS}
    for nb in (REPO / "processing_scripts" / "notebook").rglob("*.ipynb"):
        if ".ipynb_checkpoints" in nb.parts:
            continue
        assert nb.stem in listed or nb.stem in NOT_STEPS, f"{nb.name}: add it to suncat.catalog.STEPS or NOT_STEPS"


def test_every_decision_step_names_a_known_decision():
    ids = {d.id for d in catalog.DECISIONS}
    for s in catalog.STEPS:
        assert not s.decision or s.decision in ids, s.id


def _cruise(tmp_path: Path, monkeypatch) -> Path:
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    c = tmp_path / "cruises" / "T1"
    (c / "L0" / "CTD").mkdir(parents=True)
    return c


def _touch(p: Path, t: float | None = None) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("x", encoding="utf-8")
    if t is not None:
        os.utime(p, (t, t))
    return p


def _state(c: Path, step_id: str) -> catalog.StepStatus:
    sts = catalog.evaluate("T1", c, pp.product_dir)
    return next(s for s in sts if s.step.id == step_id)


def test_states_follow_the_files(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    assert _state(c, "grid").state == catalog.WAITING                       # no 1 dbar bins yet
    now = time.time()
    _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv", now - 100)
    assert _state(c, "grid").state == catalog.READY
    out = _touch(c / "L3" / "gridded" / "T1_CTD_01_L3_1m_down.csv", now - 50)
    assert _state(c, "grid").state == catalog.DONE
    _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv", now)  # rerun upstream
    assert _state(c, "grid").state == catalog.STALE
    os.utime(out, (now + 10, now + 10))
    assert _state(c, "grid").state == catalog.DONE


def test_a_missing_optional_input_is_not_a_failure(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    _touch(c / "L2" / "SUNA" / "T1__suna_L2_colocated.csv")
    st = _state(c, "bottle_cal")
    assert st.state == catalog.NOT_YET and "bottle nitrate" in st.detail
    _touch(c / "metadata" / "bottle_nitrate" / "T1_bottle_nitrate.csv")
    assert _state(c, "bottle_cal").state == catalog.READY


def _csv(p: Path, text: str) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def test_either_positions_file_is_enough_once_positions_are_filled(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv")
    assert _state(c, "sections").state == catalog.WAITING
    _touch(c / "L1" / "CTD" / "T1_CTD_01.cnv", time.time() - 100)
    _csv(c / "metadata" / "stations.csv", "cast_id,lat_deg,lon_deg\nT1_CTD_01,,\n")      # written, not filled
    assert _state(c, "sections").state == catalog.WAITING
    assert _state(c, "stations").state == catalog.DONE                                   # the file itself exists
    _csv(c / "metadata" / "T1_CTD_cast_summary.csv", "cast,latitude_start\n1,5.49\n")
    assert _state(c, "sections").state == catalog.READY


def test_out_of_date_names_the_newer_input(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    now = time.time()
    _touch(c / "L3" / "gridded" / "T1_CTD_01_L3_1m_down.csv", now - 100)
    _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv", now)
    st = _state(c, "grid")
    assert st.state == catalog.STALE and "T1_CTD_01_1m_down.cnv" in st.detail


def test_the_merge_runs_without_a_cast_map(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    _touch(c / "L1" / "SUNA" / "A0000001__L1.csv")
    _touch(c / "L1" / "CTD" / "CTD_1s" / "T1_CTD_01_1s.cnv")
    assert _state(c, "merge").state == catalog.READY


def test_next_step_is_the_first_ready_or_stale_in_order(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv")
    nxt = catalog.next_step(catalog.evaluate("T1", c, pp.product_dir))
    assert nxt is not None and nxt.step.id == "grid"


def test_the_status_command_runs_and_its_json_lists_every_step(tmp_path):
    env = dict(os.environ, CTD_PIPELINE_ROOT=str(REPO))
    r = subprocess.run([sys.executable, str(REPO / "tools" / "suncat_status.py"), "_EXAMPLE", "--json"],
                       env=env, capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr
    j = json.loads(r.stdout)
    assert [s["id"] for s in j["steps"]] == [s.id for s in catalog.STEPS]
    assert {d["id"] for d in j["decisions"]} == {d.id for d in catalog.DECISIONS}
    r = subprocess.run([sys.executable, str(REPO / "tools" / "suncat_status.py"), "--list"],
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0 and "Sea-Bird processing" in r.stdout


def test_notebooks_are_filtered_by_nbstripout_and_the_start_script_checks_it():
    attrs = (REPO / ".gitattributes").read_text(encoding="utf-8")
    assert "*.ipynb filter=nbstripout" in attrs
    start = (REPO / "Start-SUNCAT.ps1").read_text(encoding="utf-8")
    assert "filter.nbstripout.clean" in start and ".venv" in start


# --- run record and held steps (suncat.run_record) ---------------------------------------------------------------

from suncat import run_record  # noqa: E402


def _grid_cruise(c: Path) -> tuple[Path, Path]:
    now = time.time()
    out = _touch(c / "L3" / "gridded" / "T1_CTD_01_L3_1m_down.csv", now - 100)
    inp = _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv", now - 200)
    return inp, out


def test_a_rewrite_with_the_same_bytes_is_not_a_change(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    inp, _ = _grid_cruise(c)
    st = _state(c, "grid")
    run_record.record(c, "grid", st.inputs)
    inp.write_text("x", encoding="utf-8")                       # same content, new time (a Sea-Bird rerun)
    st = _state(c, "grid")
    assert st.state == catalog.DONE and "contents unchanged" in st.detail


def test_a_changed_input_is_out_of_date_by_content(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    inp, _ = _grid_cruise(c)
    run_record.record(c, "grid", _state(c, "grid").inputs)
    inp.write_text("y", encoding="utf-8")
    st = _state(c, "grid")
    assert (st.state, st.basis) == (catalog.STALE, catalog.CONTENTS) and inp.name in st.detail


def test_a_new_cast_is_a_change(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    _grid_cruise(c)
    run_record.record(c, "grid", _state(c, "grid").inputs)
    _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_02_1m_down.cnv")
    assert _state(c, "grid").basis == catalog.CONTENTS


def test_without_a_record_out_of_date_says_file_times_and_is_offered_last(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    inp, _ = _grid_cruise(c)
    os.utime(inp, None)
    sts = catalog.evaluate("T1", c, pp.product_dir)
    st = next(s for s in sts if s.step.id == "grid")
    assert st.basis == catalog.FILE_TIMES and "no run record" in st.detail
    ready = [s for s in sts if s.state == catalog.READY]
    nxt = catalog.next_step(sts)
    assert nxt is not None and (nxt.state == catalog.READY if ready else nxt.step.id == "grid")


def test_marking_current_needs_a_reason_and_shows_it(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    inp, _ = _grid_cruise(c)
    os.utime(inp, None)
    with pytest.raises(ValueError):
        run_record.record(c, "grid", _state(c, "grid").inputs, how=run_record.MARKED, reason=" ")
    run_record.record(c, "grid", _state(c, "grid").inputs, how=run_record.MARKED, reason="sandbox reproduced it")
    st = _state(c, "grid")
    assert st.state == catalog.DONE and "sandbox reproduced it" in st.record


def test_a_held_step_shows_its_reason_and_is_never_next(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    _touch(c / "L3" / "CTD" / "CTD_1m_down" / "T1_CTD_01_1m_down.cnv")
    assert _state(c, "grid").state == catalog.READY
    with pytest.raises(ValueError):
        run_record.set_held(c, "grid", "")
    run_record.set_held(c, "grid", "positions not in yet")
    st = _state(c, "grid")
    assert st.state == catalog.HELD and "positions not in yet" in st.detail
    assert all(s.step.id != "grid" for s in [catalog.next_step(catalog.evaluate("T1", c, pp.product_dir))] if s)
    run_record.set_held(c, "grid", None)
    assert _state(c, "grid").state == catalog.READY


def test_status_tool_hold_and_mark_current(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    inp, _ = _grid_cruise(c)
    os.utime(inp, None)
    env = {**os.environ, "CTD_PIPELINE_ROOT": str(tmp_path)}
    tool = [sys.executable, str(REPO / "tools" / "suncat_status.py"), "T1"]
    r = subprocess.run(tool + ["--mark-current", "grid"], capture_output=True, text=True, env=env)
    assert r.returncode == 2 and "need --reason" in r.stdout
    r = subprocess.run(tool + ["--mark-current", "grid", "--reason", "checked by eye"], capture_output=True,
                       text=True, env=env)
    assert r.returncode == 0 and "marked grid current" in r.stdout, r.stdout + r.stderr
    r = subprocess.run(tool + ["--hold", "sections", "--reason", "no positions", "--json"], capture_output=True,
                       text=True, env=env)
    j = json.loads(r.stdout)
    by = {s["id"]: s for s in j["steps"]}
    assert by["grid"]["state"] == catalog.DONE and "checked by eye" in by["grid"]["record"]
    assert by["sections"]["state"] == catalog.HELD


def test_run_notebook_records_a_catalogue_step_after_success(tmp_path, monkeypatch):
    c = _cruise(tmp_path, monkeypatch)
    _grid_cruise(c)
    sys.path.insert(0, str(REPO / "tools"))
    import run_notebook
    step = next(s for s in catalog.STEPS if s.id == "grid")
    run_notebook.note_run(REPO / step.runner, ["CRUISE_ID=T1"])
    entry = run_record.read(c)["grid"]
    assert entry["how"] == run_record.RUN and any(k.endswith("T1_CTD_01_1m_down.cnv") for k in entry["inputs"])
    run_notebook.note_run(REPO / "tools" / "run_notebook.py", ["CRUISE_ID=T1"])     # not a step: nothing written
    assert set(run_record.read(c)) == {"grid"}
