"""Which Sea-Bird settings made each cruise's CTD files, read from the files' own headers. Reads only.

    python tools/check_sbe_settings.py P45_06 P45_07 P45_08

For the 1 s files (L1/CTD/CTD_1s) and the 1 m down-cast files (L3/CTD/CTD_1m_down) it reads the Bin Average lines
(date and Sea-Bird version, bin type and size, exclude bad scans, minimum scans per bin), the Loop Edit and Derive
dates, and whether sound velocity (svCM) was derived, then groups the casts that share the same settings. Files
made at different times with different settings show up as separate groups.

What should hold (docs/PROCESSING_PARAMETERS.md):
  1 s full cast   binavg_excl_bad_scans = no: the SUNA merge and step03 match frames to it by time, so it must
                  keep every second, holds and bottle stops included. With "yes" it has holes wherever Loop Edit
                  flagged scans, and step03 would take temperature, salinity and pressure from far-away seconds
                  (it now leaves them empty instead, see suncat.ctdmatch).
  1 m down-cast   binavg_excl_bad_scans = yes: Loop Edit's flags remove the up-cast and the loops.
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import project_paths as pp  # noqa: E402

KEYS = ("binavg_bintype", "binavg_binsize", "binavg_excl_bad_scans", "binavg_min_scans_bin")
EXPECT = {"ctd_1s": "no", "ctd_grid_1m_down": "yes"}


def header(path: Path) -> dict:
    head = path.read_text(encoding="latin-1", errors="replace").split("*END*", 1)[0]
    out = {}
    for ln in head.splitlines():
        m = re.match(r"#\s*(\w+)\s*=\s*(.*)", ln)
        if m and m.group(1) in KEYS:
            out[m.group(1)] = m.group(2).strip()
        for stage in ("binavg", "loopedit", "derive"):
            if ln.startswith(f"# {stage}_date"):
                v = ln.split("=", 1)[1].strip()
                out[f"{stage}_date"] = v.split(",")[0].strip()
                if stage == "binavg":
                    out["sbe_version"] = v.split(",")[-1].strip()
    out["svCM"] = "yes" if re.search(r"#\s*name\s+\d+\s*=\s*svCM", head) else "no"
    return out


def _when(date: str):
    try:
        return datetime.strptime(" ".join(date.split()[:3]), "%b %d %Y")
    except ValueError:
        return datetime.max


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cruises", nargs="+")
    a = ap.parse_args()
    bad = 0
    for cruise in a.cruises:
        print(f"\n{cruise}")
        for key in ("ctd_1s", "ctd_grid_1m_down"):
            d = pp.product_dir(cruise, key)
            files = sorted(d.glob("*.cnv")) if d.exists() else []
            if not files:
                print(f"  {key}: no files in {d}"); continue
            groups = defaultdict(list)
            for f in files:
                h = header(f)
                sig = (h.get("binavg_excl_bad_scans", "?"), h.get("binavg_min_scans_bin", "?"),
                       h.get("binavg_bintype", "?"), h.get("binavg_binsize", "?"), h.get("svCM", "?"),
                       h.get("sbe_version", "?"), " ".join(h.get("binavg_date", "?").split()[:3]))
                groups[sig].append(re.sub(r"_(1s|1m.*|down.*)$", "", f.stem, flags=re.I)[-6:])
            for (excl, mins, btype, bsize, sv, ver, date), casts in sorted(groups.items(), key=lambda g: _when(g[0][6])):
                ok = excl == EXPECT[key]
                bad += not ok
                print(f"  {key:12s} excl_bad_scans={excl:3s} min_scans_bin={mins:2s} bins={bsize} {btype:9s} "
                      f"svCM={sv:3s} SBE {ver:11s} made {date}: {len(casts)} casts ({', '.join(casts)})"
                      f"{'' if ok else '   <-- expected excl_bad_scans=' + EXPECT[key]}")
    if bad:
        print(f"\n{bad} group(s) differ from the expected Bin Average setting (see the docstring: "
              "python tools/check_sbe_settings.py --help)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
