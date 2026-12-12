"""step01's command-line options (suncat.sbe.run_options): a script can choose the cruise without editing step01."""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

from suncat.sbe.run_options import Step01Options, check_cruise_folder, parse_step01_args

STEP01 = Path(__file__).resolve().parents[1] / "processing_scripts" / "notebook" / "step01_run_sbe_processing_v2.py"


def test_no_options_leaves_every_file_value_in_charge():
    o = parse_step01_args([])
    assert o == Step01Options() and not o.any_given()


def test_cruise_bottles_and_run_are_read():
    o = parse_step01_args(["--cruise", "P45_06", "--no-bottles", "--run"])
    assert (o.cruise, o.bottles, o.run_sbe) == ("P45_06", False, True) and o.any_given()
    o = parse_step01_args(["--bottles", "--dry-run"])
    assert (o.cruise, o.bottles, o.run_sbe) == (None, True, False)


def test_unknown_options_such_as_a_kernels_are_ignored():
    o = parse_step01_args(["-f", "kernel-123.json", "--cruise", "P45_07", "--HistoryManager.enabled=False"])
    assert o.cruise == "P45_07" and o.bottles is None and o.run_sbe is None


@pytest.mark.parametrize("bad", ["../P45_06", "P45_06/..", r"C:\x", "P45 06", "P45.06", ""])
def test_a_cruise_id_that_could_leave_the_cruises_folder_is_refused(bad):
    with pytest.raises(SystemExit):
        parse_step01_args(["--cruise", bad])


def test_a_cruise_without_a_folder_is_refused_and_the_known_ones_are_named(tmp_path):
    (tmp_path / "P45_06").mkdir()
    (tmp_path / "_TEMPLATE").mkdir()
    assert check_cruise_folder(tmp_path, "P45_06") == tmp_path / "P45_06"
    with pytest.raises(SystemExit, match="Cruises here: P45_06$"):
        check_cruise_folder(tmp_path, "P45_09")


def test_step01_applies_each_option_after_its_file_value():
    """The overrides sit right after the lines they override, so a file edit and an option cannot both be lost."""
    src = STEP01.read_text(encoding="utf-8")
    ast.parse(src)
    for setting, flag in (("CRUISE_ID  = ", "_CLI.cruise"), ("APPLY_BOTTLES      = ", "_CLI.bottles"),
                          ("RUN_SBE_COMMANDS = ", "_CLI.run_sbe")):
        i = src.index("\n" + setting) + 1          # the assignment at the start of a line, not a mention
        assert src.index(flag, i) - i < 200, f"{flag} is not applied right after {setting.strip()}"
    assert "parse_step01_args(sys.argv[1:])" in src
    assert "CRUISE_DIR = check_cruise_folder(CRUISES_ROOT, CRUISE_ID)" in src
