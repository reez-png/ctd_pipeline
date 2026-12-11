"""suncat.sbe.psa_settings.check flags a 1 s Bin Average PSA that excludes bad scans."""
from suncat.sbe.psa_settings import check, psa_values

BINAVG = """<?xml version="1.0" encoding="UTF-8"?>
<Bin_Average >
<ServerName value="Bin Average" />
<BinType value="{bt}" />
<BinSize value="1.000000" />
<ExcludeMarkedBad value="{ex}" />
<MinScansPerBin value="{mn}" />
</Bin_Average>
"""


def _write(d, name, bt, ex, mn):
    (d / name).write_text(BINAVG.format(bt=bt, ex=ex, mn=mn), encoding="latin-1")


def test_settings_as_documented_pass(tmp_path):
    _write(tmp_path, "08d_binavg_1s_full.psa", 4, 0, 1)
    _write(tmp_path, "08b_binavg_1m_down.psa", 1, 1, 1)
    assert check(tmp_path) == []
    assert psa_values(tmp_path / "08d_binavg_1s_full.psa")["BinType"] == "4"


def test_excluding_bad_scans_in_the_1s_psa_is_reported(tmp_path):
    _write(tmp_path, "08d_binavg_1s_full.psa", 4, 1, 2)
    _write(tmp_path, "08b_binavg_1m_down.psa", 1, 1, 1)
    p = check(tmp_path)
    assert len(p) == 2 and "ExcludeMarkedBad = '1', expected '0'" in p[0] and "MinScansPerBin" in p[1]


def test_missing_psa_is_left_to_step01(tmp_path):
    assert check(tmp_path) == []
