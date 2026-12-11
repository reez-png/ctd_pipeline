"""suncat.sbe.afm: which SBE 55 firings DatCnv can place in a cast (synthetic .afm files)."""
from __future__ import annotations

from suncat.sbe.afm import describe_unusable, read_afm, usable_firing_count

HEADER = """* Sea-Bird SBE 19plus V2 Data File:
* FileName = C:\\X\\TEST_CTD_01.afm
* SBE 55 V 1.4.1  SERIAL NO. 1  01 Jan 2030 10:00:00
* SBE 55 is NOT ARMED
* A>
*END*

"""


def _write(tmp_path, body, name="c.afm"):
    p = tmp_path / name
    p.write_bytes((HEADER + body).encode("latin-1"))
    return p


def test_confirmed_firings_with_scan_data_are_usable(tmp_path):
    body = ("1  1   01 Jan 2030 09:34:10  confirmed   13.4  1801\n"
            "    008300070A\n    008300070B\n"
            "2  2   01 Jan 2030 09:34:12  confirmed   13.3  1807\n"
            "    0082000711\n")
    fs = read_afm(_write(tmp_path, body))
    assert [f.bottle for f in fs] == [1, 2]
    assert fs[0].status == "confirmed" and fs[0].scan == 1801 and len(fs[0].data_lines) == 2
    assert usable_firing_count(tmp_path / "c.afm") == 2
    assert describe_unusable(tmp_path / "c.afm") == ""


def test_user_cmd_records_without_scan_data_are_not_usable(tmp_path):
    """The P45_07_CTD_05 pattern: records fired by command at one second, scan field 0, blank scan lines."""
    body = "".join(f"{b}  1   01 Jan 2030 10:49:44  user cmd   13.4  0\n" + "    \n" * 5 for b in range(1, 7))
    p = _write(tmp_path, body)
    fs = read_afm(p)
    assert len(fs) == 6 and {f.status for f in fs} == {"user cmd"}
    assert usable_firing_count(p) == 0
    why = describe_unusable(p)
    assert "6 firing record(s), none usable" in why and "'user cmd'" in why and "all at 01 Jan 2030 10:49:44" in why


def test_header_only_afm_has_no_firings(tmp_path):
    p = _write(tmp_path, "")
    assert read_afm(p) == [] and usable_firing_count(p) == 0 and describe_unusable(p) == ""


def test_a_command_firing_with_scan_data_still_counts(tmp_path):
    """A bottle fired by command in the water records scans; only the missing data makes a record unusable."""
    p = _write(tmp_path, "1  1   01 Jan 2030 09:40:00  user cmd   13.4  2200\n    0083000701\n")
    assert usable_firing_count(p) == 1


def test_one_usable_firing_among_unusable_ones_counts(tmp_path):
    body = ("1  1   01 Jan 2030 10:49:44  user cmd   13.4  0\n    \n"
            "2  2   01 Jan 2030 09:34:12  confirmed   13.3  1807\n    0082000711\n")
    p = _write(tmp_path, body)
    assert usable_firing_count(p) == 1 and describe_unusable(p) == ""


def test_no_end_marker_means_no_firings(tmp_path):
    p = tmp_path / "x.afm"
    p.write_text("* just a status dump\n1  1   01 Jan 2030 09:34:10  confirmed   13.4  1801\n", encoding="latin-1")
    assert read_afm(p) == []


def test_an_unknown_record_layout_is_kept_and_counted(tmp_path):
    """A record this reader cannot parse fully is still counted, so step01 never drops real bottles silently."""
    p = _write(tmp_path, "1  1   2030-01-01T09:34:10 confirmed 1801\n")
    assert usable_firing_count(p) == 1
