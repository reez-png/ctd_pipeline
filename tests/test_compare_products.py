"""tools/compare_products.py: text and flag columns with empty cells.

Under pandas 3, astype(str) keeps empty cells as NaN, so the old string comparison counted every empty cell
in a text or flag column as moved, even between identical files (seen in the 12 Dec P45_06 sandbox run).
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import compare_products as cp  # noqa: E402

HEADER = "pressure_dbar,flag,cast,value\n"


def _write(tmp_path: Path, name: str, rows: str) -> Path:
    p = tmp_path / name
    p.write_text(HEADER + rows, encoding="utf-8")
    return p


def _moved(a: Path, b: Path) -> dict:
    return {c: n for c, n, *_ in cp.compare(a, b)["moved"]}


ROWS = "1,True,C1,0.5\n2,,C1,\n3,False,,0.7\n4,,,\n"


def test_identical_files_with_empty_text_and_flag_cells_do_not_move(tmp_path):
    a = _write(tmp_path, "a.csv", ROWS)
    b = _write(tmp_path, "b.csv", ROWS)
    assert _moved(a, b) == {}


def test_a_flag_that_changes_is_still_reported(tmp_path):
    a = _write(tmp_path, "a.csv", ROWS)
    b = _write(tmp_path, "b.csv", ROWS.replace("1,True", "1,False"))
    assert _moved(a, b) == {"flag": 1}


@pytest.mark.parametrize("old,new", [("2,,C1", "2,True,C1"), ("1,True", "1,")])
def test_empty_on_one_side_only_is_reported(tmp_path, old, new):
    a = _write(tmp_path, "a.csv", ROWS)
    b = _write(tmp_path, "b.csv", ROWS.replace(old, new))
    assert _moved(a, b) == {"flag": 1}


def test_text_column_change_is_reported(tmp_path):
    a = _write(tmp_path, "a.csv", ROWS)
    b = _write(tmp_path, "b.csv", ROWS.replace("3,False,,", "3,False,C2,"))
    assert _moved(a, b) == {"cast": 1}
