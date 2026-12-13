"""suncat.btl and tools/export_btl_pierre.py on synthetic Bottle Summary files (no cruise data)."""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path

import pytest

from suncat import btl as B
from suncat.sbe.psa_fields import blank_output_fields

REPO = Path(__file__).resolve().parents[1]
W = 11


def _cells(values):
    return "".join(f"{v:>{W}}" for v in values)


def make_btl(path: Path, names, bottles, minmax=True, header_extra=(), sigma=False):
    """bottles: list of (position, 'Dec 02 2026', 'HH:MM:SS', avg, sdev, min, max) with lists of cell strings."""
    lines = ["* Sea-Bird SBE19plus V 2.5.2  Data File:",
             "* FileName = C:\\cruise\\L0\\CTD\\" + path.stem + ".hex",
             *header_extra,
             "# <WET_LabsCStar SensorID=\"71\" >",
             "#   <PathLength>0.250</PathLength>",
             "# </WET_LabsCStar>",
             _cells(["Bottle", "Date"]) + _cells(names),
             _cells(["Position", "Time"])]
    for pos, day, hms, avg, sd, mn, mx in bottles:
        lines.append(_cells([str(pos), day]) + _cells(avg) + " (avg)")
        lines.append(_cells(["", hms]) + _cells(sd) + " (sdev)")
        if minmax:
            lines.append(_cells(["", ""]) + _cells(mn) + " (min)")
            lines.append(_cells(["", ""]) + _cells(mx) + " (max)")
    enc = "cp1252" if sigma else "utf-8"
    path.write_bytes(("\r\n".join(lines) + "\r\n").encode(enc))
    return path


NAMES = ["PrdM", "Tv290C", "C0S/m", "Sal00", "Sbeox0Mm/L", "CStarAt0", "FlECO-AFL", "Par/sat/log"]
B1 = ("1", "Dec 02 2026", "14:37:49",
      ["50.123", "25.1234", "5.432100", "35.1234", "200.000", "0.4000", "0.8000", "10.000"],
      ["0.050", "0.0010", "0.000100", "0.0012", "0.500", "0.0100", "0.0100", "0.100"],
      ["50.000", "25.1200", "5.432000", "35.1200", "199.500", "0.3900", "0.7900", "9.900"],
      ["50.200", "25.1250", "5.432200", "35.1250", "200.500", "0.4100", "0.8100", "10.100"])
B2 = ("2", "Dec 02 2026", "14:39:01",
      ["10.000", "28.0000", "5.700000", "35.0000", "210.000", "", "0.5000", "100.000"],
      ["0.050", "0.0010", "0.000100", "0.0012", "0.500", "", "0.0100", "1.000"],
      ["9.900", "27.9900", "5.699000", "34.9900", "209.500", "", "0.4900", "99.000"],
      ["10.100", "28.0100", "5.701000", "35.0100", "210.500", "", "0.5100", "101.000"])


def test_parse_keeps_cells_as_printed(tmp_path):
    b = B.parse_btl(make_btl(tmp_path / "P45_08_CTD_03.btl", NAMES, [B1, B2]))
    assert b.cast_id == "P45_08_CTD_03" and b.variables == NAMES and b.stats == list(B.STAT_ORDER)
    assert [r["bottle_position"] for r in b.rows] == ["1", "2"]
    r = b.rows[0]
    assert (r["date"], r["time"], r["PrdM_avg"], r["C0S/m_max"]) == ("2026-12-02", "14:37:49", "50.123", "5.432200")
    assert b.rows[1]["CStarAt0_avg"] == ""            # a blank cell stays blank
    assert r["source_hex_file"] == "P45_08_CTD_03.hex"


def test_min_max_optional(tmp_path):
    b = B.parse_btl(make_btl(tmp_path / "c.btl", NAMES, [B1, B2], minmax=False))
    assert b.stats == ["avg", "sdev"] and len(b.rows) == 2 and "PrdM_min" not in b.rows[0]


@pytest.mark.parametrize("old,new", [("    50.123", "   50.123 "),     # value shifted inside its slot
                                     ("    25.1200", "  25.1200  ")])  # min row shifted, digits split
def test_misaligned_row_is_an_error(tmp_path, old, new):
    p = make_btl(tmp_path / "c.btl", NAMES, [B1])
    text = p.read_text(encoding="utf-8")
    assert old in text
    p.write_text(text.replace(old, new, 1), encoding="utf-8")
    with pytest.raises(ValueError):
        B.parse_btl(p)


def test_header_values(tmp_path):
    hdr = ["* NMEA Latitude = 05 24.30 N", "* NMEA Longitude = 000 09.06 W"]
    b = B.parse_btl(make_btl(tmp_path / "c.btl", NAMES, [B1], header_extra=hdr))
    lat, lon = B.nmea_position(b.header)
    assert lat == pytest.approx(5.405) and lon == pytest.approx(-0.151)
    assert B.cstar_path_length("\n".join(b.header)) == 0.25


def test_depth_matches_unesco_check_value():
    # UNESCO Technical Paper 44 check value: 10000 dbar at 30 deg latitude is 9712.653 m
    assert B.depth_salt_water(10000.0, 30.0) == pytest.approx(9712.653, abs=1e-3)


def _tool():
    spec = importlib.util.spec_from_file_location("export_btl_pierre", REPO / "tools" / "export_btl_pierre.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_export_template_and_sources(tmp_path):
    src = tmp_path / "Bottle"
    src.mkdir()
    make_btl(src / "P45_08_CTD_03.btl", NAMES, [B1, B2])
    st = tmp_path / "stations.csv"
    st.write_text("cast_id,station,date_time_utc_start,lat_deg,lon_deg,position_source\n"
                  "P45_08_CTD_03,J1,2026-12-02 14:20:00,5.4050,-0.1510,nmea\n", encoding="utf-8")
    tool = _tool()
    assert tool.main(["--input", str(src), "--stations", str(st)]) == 0
    out = src / "Pierre_CSV"
    with (out / "P45_08_CTD_03.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
        assert list(rows[0]) == tool.TEMPLATE
    r = rows[0]
    assert r["Date"] == "Dec 02 2026" and r["Time"] == "14:37:49" and r["Pressure [dBar]"] == "50.123"
    assert (r["Latitude"], r["Longitude"]) == ("5.40500", "-0.15100")
    assert float(r["Depth [m]"]) == pytest.approx(B.depth_salt_water(50.123, 5.405), abs=1e-3)
    assert float(r["DO [ml/l] 1"]) == pytest.approx(200.0 / 44.66, abs=1e-4)
    assert float(r["Beam Transmission [%}"]) == pytest.approx(100 * math.exp(-0.4 * 0.25), abs=1e-4)
    assert r["Fluorescence [mg/m3]"] == "0.8000"
    assert r[" PAR/Irradiance [W/m2]"] == "" and r["Temperature [C] 2"] == "" and r["DO [umol/kg] 1"] == ""
    assert rows[1]["Beam Transmission [%}"] == ""     # no attenuation, no transmission
    with (out / "P45_08_bottles_pierre.csv").open(encoding="utf-8") as f:
        comb = list(csv.DictReader(f))
    assert comb[0]["position_source"] == "stations.csv" and comb[0]["depth_source"].startswith("UNESCO")
    assert comb[0]["par_source"].startswith("left blank")
    notes = (out / "export_notes.txt").read_text(encoding="utf-8")
    assert "Temperature [C] 2: single temperature sensor" in notes
    with (out / "P45_08_bottles_native.csv").open(encoding="utf-8-sig") as f:
        nat = list(csv.DictReader(f))
    assert nat[0]["Sbeox0Mm/L_sdev"] == "0.500" and nat[0]["cast_id"] == "P45_08_CTD_03"


def test_export_prefers_seabird_derived_values(tmp_path):
    names = NAMES + ["DepSM", "Sbox0Mm/Kg", "Sigma-\u00e900"]
    b = list(B1)
    b[3:] = [B1[3 + i] + ["49.800", "195.000", "23.0000"] for i in range(4)]
    src = tmp_path / "Bottle"
    src.mkdir()
    make_btl(src / "P45_08_CTD_04.btl", names, [tuple(b)], sigma=True)
    tool = _tool()
    tool.main(["--input", str(src), "--par-umol-per-joule", "4.57"])
    with (src / "Pierre_CSV" / "P45_08_bottles_pierre.csv").open(encoding="utf-8") as f:
        r = next(csv.DictReader(f))
    assert r["Depth [m]"] == "49.800" and r["depth_source"] == "btl DepSM"
    assert r["DO [umol/kg] 1"] == "195.000" and r["do_umolkg_source"] == "btl Sbox0Mm/Kg"
    assert float(r[" PAR/Irradiance [W/m2]"]) == pytest.approx(10.0 / 4.57, abs=1e-4)


def test_umolkg_from_sigma_theta_when_not_derived(tmp_path):
    names = NAMES + ["Sigma-\u00e900"]
    b = (B1[0], B1[1], B1[2], *[v + ["23.0000"] for v in B1[3:]])
    src = tmp_path / "Bottle"
    src.mkdir()
    make_btl(src / "P45_08_CTD_05.btl", names, [b], sigma=True)
    _tool().main(["--input", str(src)])
    with (src / "Pierre_CSV" / "P45_08_bottles_pierre.csv").open(encoding="utf-8") as f:
        r = next(csv.DictReader(f))
    # Sea-Bird: umol/kg = ml/l x 44660 / (sigma-theta + 1000); with ml/l = (umol/L) / 44.66 that is umol/L x 1000/(1000+sigma)
    assert float(r["DO [umol/kg] 1"]) == pytest.approx(200.0 * 1000 / 1023.0, abs=1e-3)


def test_cast_ids_canonical_and_strays_skipped(tmp_path, capsys):
    src = tmp_path / "Bottle"
    src.mkdir()
    make_btl(src / "p45_08_ctd_03.btl", NAMES, [B1])          # Bottle Summary's lower-case name
    make_btl(src / "P45_08_CTD_03_test.btl", NAMES, [B1])     # a GUI test run's leftover
    _tool().main(["--input", str(src)])
    assert "Skipped (not <CRUISE>_CTD_<n>.btl): P45_08_CTD_03_test.btl" in capsys.readouterr().out
    assert (src / "Pierre_CSV" / "P45_08_CTD_03.csv").exists()
    with (src / "Pierre_CSV" / "P45_08_bottles_pierre.csv").open(encoding="utf-8") as f:
        assert {r["cast_id"] for r in csv.DictReader(f)} == {"P45_08_CTD_03"}


def test_two_files_for_one_cast_is_an_error(tmp_path):
    src = tmp_path / "Bottle"
    src.mkdir()
    make_btl(src / "P45_08_CTD_03.btl", NAMES, [B1])
    make_btl(src / "p45_08_ctd_03.btl", NAMES, [B1])
    if len(list(src.iterdir())) < 2:
        pytest.skip("case-insensitive file system")
    with pytest.raises(SystemExit):
        _tool().main(["--input", str(src)])


def test_blank_output_fields():
    psa = ('<InputDir value="C:\\old\\L0" />\n<OutputDir value="C:\\old\\L1" />\n'
           '<NameAppend value="_test" />\n<OutputFile value="P45_06_CTD_01" />\n<CreateFile value="2" />')
    text, removed = blank_output_fields(psa)
    assert removed == {"InputDir": "C:\\old\\L0", "OutputDir": "C:\\old\\L1", "NameAppend": "_test",
                       "OutputFile": "P45_06_CTD_01"}
    assert '<NameAppend value="" />' in text and '<CreateFile value="2" />' in text
    assert blank_output_fields(text)[1] == {}


def test_cruise_mode_reads_positions_from_the_cast_summary(tmp_path, monkeypatch):
    """P45_07 has a cast summary and no stations.csv; the export used to read stations.csv only, so its positions
    came out blank while step06 and step08 found them (Dec 2026). Cruise mode now reads what they read."""
    cruise = tmp_path / "cruises" / "P45_07"
    src = cruise / "L2" / "CTD" / "Bottle"
    src.mkdir(parents=True)
    make_btl(src / "P45_07_CTD_02.btl", NAMES, [B1])
    meta = cruise / "metadata"
    meta.mkdir()
    (meta / "P45_07_CTD_cast_summary.csv").write_text(
        "cast,date_time_utc_start,latitude_start,longitude_start\n2,2026-07-29 11:43:00,5.494495,-0.002414\n",
        encoding="utf-8")
    monkeypatch.setenv("CTD_PIPELINE_ROOT", str(tmp_path))
    assert _tool().main(["P45_07"]) == 0
    with (src / "Pierre_CSV" / "P45_07_bottles_pierre.csv").open(encoding="utf-8") as f:
        r = next(csv.DictReader(f))
    assert (r["Latitude"], r["Longitude"]) == ("5.49449", "-0.00241")
    assert r["position_source"] == "cast start position (P45_07_CTD_cast_summary.csv)"
