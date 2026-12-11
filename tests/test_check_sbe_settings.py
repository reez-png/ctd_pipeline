"""tools/check_sbe_settings.py groups casts by the Bin Average settings in their headers and flags a 1 s file
made with excl_bad_scans = yes."""
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _cnv(path, excl, mins, date, svcm):
    path.parent.mkdir(parents=True, exist_ok=True)
    names = ["# name 0 = prdM: Pressure", "# name 1 = t090C: Temperature"] + (["# name 2 = svCM: Sound Velocity"] if svcm else [])
    path.write_text("\n".join(["* Sea-Bird", *names, f"# binavg_date = {date}, 7.26.7.129", "# binavg_bintype = seconds",
                               "# binavg_binsize = 1", f"# binavg_excl_bad_scans = {excl}", f"# binavg_min_scans_bin = {mins}",
                               "*END*", "  1.000 20.000"]) + "\n", encoding="latin-1")


def test_groups_and_flags(tmp_path):
    c = tmp_path / "cruises" / "ZZ_03" / "L1" / "CTD" / "CTD_1s"
    _cnv(c / "ZZ_03_CTD_01_1s.cnv", "no", 1, "Sep 26 2026 00:29:02", True)
    _cnv(c / "ZZ_03_CTD_02_1s.cnv", "yes", 2, "Dec 10 2026 23:51:35", False)
    r = subprocess.run([sys.executable, str(REPO / "tools" / "check_sbe_settings.py"), "ZZ_03"], capture_output=True,
                       text=True, env=dict(os.environ, CTD_PIPELINE_ROOT=str(tmp_path)), timeout=60)
    assert r.returncode == 0, r.stderr
    lines = [l for l in r.stdout.splitlines() if "ctd_1s" in l]
    assert len(lines) == 2
    assert "excl_bad_scans=no" in lines[0] and "CTD_01" in lines[0] and "<--" not in lines[0]
    assert "excl_bad_scans=yes" in lines[1] and "CTD_02" in lines[1] and "<-- expected excl_bad_scans=no" in lines[1]
