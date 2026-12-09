"""Read Sea-Bird Bottle Summary (.btl) files, keeping every statistic exactly as printed.

Bottle Summary writes, for each bottle, the bottle position and date/time, then for every variable the mean and
standard deviation, and the minimum and maximum when that option is on (SBE Data Processing manual, Bottle Summary).
The layout is fixed width, 11 characters per column, two rows of title:

        Bottle        Date      Sal00       PrdM ...
      Position        Time
          1    Dec 02 2026    35.1234    50.123 ... (avg)
                  14:37:49     0.0012     0.050 ... (sdev)
                               35.1200    50.000 ... (min)
                               35.1250    50.200 ... (max)

Reading by column position rather than by splitting on spaces is what lets a blank cell stay blank and keeps a
min or max row from being taken for a new bottle. Any row that does not line up is an error, not a guess, so a
malformed file cannot yield a partial table without saying so.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from datetime import date, time
from pathlib import Path
from typing import Dict, List, Optional

WIDTH = 11
STAT_ORDER = ("avg", "sdev", "min", "max")
MONTHS = {m: i for i, m in enumerate("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split(), 1)}
_NUM = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?")
_TAG = re.compile(r"\((avg|sdev|min|max)\)\s*$")
BASE_FIELDS = ["cast_id", "source_file", "source_hex_file", "bottle_position", "date", "time"]


@dataclass
class BtlFile:
    path: Path
    cast_id: str
    variables: List[str]
    stats: List[str]                       # ("avg", "sdev") or ("avg", "sdev", "min", "max")
    rows: List[Dict[str, str]]             # one per bottle: BASE_FIELDS + "<var>_<stat>"
    header: List[str] = field(default_factory=list)   # the '*' and '#' lines, for NMEA fixes and the config

    @property
    def fields(self) -> List[str]:
        return BASE_FIELDS + [f"{v}_{s}" for s in self.stats for v in self.variables]


def _read_lines(path: Path) -> List[str]:
    raw = path.read_bytes()
    try:
        return raw.decode("utf-8-sig").splitlines()
    except UnicodeDecodeError:
        return raw.decode("cp1252").splitlines()   # Sea-Bird writes theta in sigma-theta's name as 0xE9


def parse_btl(path: Path) -> BtlFile:
    """Parse one .btl file. The cast id is the file stem (``P45_08_CTD_03``), as everywhere in the pipeline."""
    path = Path(path)
    lines = _read_lines(path)
    h = next((i for i, ln in enumerate(lines) if re.match(r"^\s*Bottle\s+Date\b", ln)), None)
    if h is None:
        raise ValueError(f"{path.name}: no 'Bottle ... Date' title row")
    title = lines[h].rstrip()
    prefix = title.index("Date") + len("Date")
    if prefix % WIDTH:
        raise ValueError(f"{path.name}: the Date column ends at {prefix}, not on an {WIDTH}-character boundary")
    names = [title[i:i + WIDTH].strip() for i in range(prefix, len(title), WIDTH)]
    if not names or any(not n for n in names) or len(set(names)) != len(names):
        raise ValueError(f"{path.name}: empty or duplicate variable names in the title row")
    end = prefix + WIDTH * len(names)

    hex_file = ""
    for ln in lines[:h]:
        if re.match(r"^\*\s*FileName\s*=", ln, re.I):
            hex_file = re.split(r"[/\\]", ln.split("=", 1)[1].strip())[-1]
            break

    rows: List[Dict[str, str]] = []
    row: Optional[Dict[str, str]] = None
    seen: List[str] = []
    stats_layout: Optional[tuple] = None

    def close(lineno: int) -> None:
        nonlocal stats_layout
        if row is None:
            return
        got = tuple(seen)
        if got not in (STAT_ORDER[:2], STAT_ORDER):
            raise ValueError(f"{path.name}:{lineno}: bottle {row['bottle_position']} has statistics {got}")
        if stats_layout is None:
            stats_layout = got
        elif got != stats_layout:
            raise ValueError(f"{path.name}:{lineno}: bottle {row['bottle_position']} has {got}, "
                             f"earlier bottles {stats_layout}")

    for lineno, ln in enumerate(lines[h + 1:], h + 2):
        if not ln.strip() or re.match(r"^\s*Position\s+Time\b", ln):
            continue
        tag = _TAG.search(ln)
        if not tag or tag.start() < end or ln[end:tag.start()].strip():
            raise ValueError(f"{path.name}:{lineno}: row does not line up with the title columns")
        stat = tag.group(1)
        if stat == "avg":
            close(lineno)
            pos = ln[:WIDTH].strip()
            date_txt = ln[prefix - WIDTH:prefix].split()
            if not pos.isdigit() or len(date_txt) != 3:
                raise ValueError(f"{path.name}:{lineno}: no bottle position and date on the (avg) row")
            mon, day, year = date_txt
            iso = date(int(year), MONTHS[mon.title()], int(day)).isoformat()
            row = {"cast_id": path.stem, "source_file": path.name, "source_hex_file": hex_file,
                   "bottle_position": pos, "date": iso, "time": ""}
            rows.append(row)
            seen = []
        if row is None or len(seen) >= 4 or stat != STAT_ORDER[len(seen)]:
            raise ValueError(f"{path.name}:{lineno}: unexpected ({stat}) row")
        seen.append(stat)
        if stat == "sdev":
            row["time"] = time.fromisoformat(ln[prefix - WIDTH:prefix].strip()).isoformat()
        lead = ln[:prefix] if stat in ("min", "max") else ln[:prefix - WIDTH] if stat == "sdev" else ""
        if lead.strip():
            raise ValueError(f"{path.name}:{lineno}: text before the first variable on a ({stat}) row")
        for i, name in enumerate(names):
            slot = ln[prefix + i * WIDTH: prefix + (i + 1) * WIDTH]
            cell = slot.strip()
            # Sea-Bird right-aligns every value in its 11-character slot; a value that does not reach the slot's
            # end has been shifted, and its digits may have been cut between two columns.
            if cell and (len(slot) < WIDTH or slot[-1] == " " or not _NUM.fullmatch(cell)):
                raise ValueError(f"{path.name}:{lineno}: {name} ({stat}) {slot!r} is not a right-aligned number")
            row[f"{name}_{stat}"] = cell
    close(len(lines))
    if not rows:
        raise ValueError(f"{path.name}: no bottles")
    header = [ln for ln in lines[:h] if ln.startswith(("*", "#"))]
    return BtlFile(path, path.stem, names, list(stats_layout), rows, header)


# ---------------------------------------------------------------------------
# Header values
# ---------------------------------------------------------------------------
def nmea_position(header: List[str]):
    """(lat, lon) in decimal degrees from '* NMEA Latitude/Longitude = dd mm.mm H' lines, else None."""
    out = {}
    for ln in header:
        m = re.match(r"^\*\s*NMEA\s+(Latitude|Longitude)\s*=\s*(\d+)\s+([\d.]+)\s*([NSEW])", ln, re.I)
        if m:
            val = int(m.group(2)) + float(m.group(3)) / 60.0
            out[m.group(1).lower()] = -val if m.group(4).upper() in "SW" else val
    if "latitude" in out and "longitude" in out:
        return out["latitude"], out["longitude"]
    return None


def cstar_path_length(text: str) -> Optional[float]:
    """C-Star path length (m) from the instrument configuration, whether in a .xmlcon or a .btl/.cnv header."""
    m = re.search(r"<WET_LabsCStar\b[^>]*>(.*?)</WET_LabsCStar>", text, re.S)
    if m:
        pl = re.search(r"<PathLength>\s*([0-9.]+)\s*</PathLength>", m.group(1))
        if pl and float(pl.group(1)) > 0:
            return float(pl.group(1))
    return None


# ---------------------------------------------------------------------------
# Sea-Bird's own formulas (SBE Data Processing manual, Derived Parameter Formulas)
# ---------------------------------------------------------------------------
OXYGEN_UMOL_PER_ML = 44.660   # the manual's oxygen [umol/kg] = oxygen [ml/l] x 44660 / (sigma-theta + 1000)


def depth_salt_water(p_dbar: float, lat_deg: float) -> float:
    """Depth (m) from pressure, the UNESCO 1983 formula Sea-Bird uses for depSM."""
    x = math.sin(math.radians(lat_deg)) ** 2
    gr = 9.780318 * (1.0 + (5.2788e-3 + 2.36e-5 * x) * x) + 1.092e-6 * p_dbar
    d = (((-1.82e-15 * p_dbar + 2.279e-10) * p_dbar - 2.2512e-5) * p_dbar + 9.72659) * p_dbar
    return d / gr
