"""Read an SBE 55 auto-fire log (.afm) and say which firings DatCnv can use.

SeatermAF writes the SBE 55 status as '*' header lines, then '*END*', then one record per firing:

    1  1   29 Jul 2026 15:34:10  confirmed   13.4  1801
        008300070A
        008300070B
        ...

bottle number, position, date and time, status, battery volts, a scan field, then lines of the scans the SBE 55
recorded at the firing. DatCnv takes the bottle scans from these. A record with no scan data cannot be placed in the
cast. P45_07_CTD_05.afm holds six such records, all 'user cmd', all at 16:49:44 (5 s before the SBE 55 status was
read for the upload), each with scan field 0 and blank scan lines; DatCnv wrote no .ros and Bottle Summary failed.
An .afm with no records at all (P45_08_CTD_09, status header only) makes bottle-mode DatCnv stop without output.
step01 processes a cast profile-only unless its .afm holds at least one usable firing.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

_RECORD = re.compile(
    r"^\s*(?P<bottle>\d+)\s+(?P<position>\d+)\s+"
    r"(?P<time>\d{1,2}\s+\w{3}\s+\d{4}\s+\d{1,2}:\d{2}:\d{2})\s+"
    r"(?P<status>.*?)\s+(?P<volts>\d+(?:\.\d+)?)\s+(?P<scan>\d+)\s*$"
)
_LOOSE = re.compile(r"^\s*\d+\s+\d+\s")


@dataclass
class Firing:
    bottle: int
    position: int
    time: str
    status: str
    scan: int
    data_lines: list = field(default_factory=list)

    @property
    def usable(self) -> bool:
        """DatCnv can place it: a nonzero scan field or at least one recorded scan line."""
        return self.scan > 0 or any(s.strip() for s in self.data_lines)


def read_afm(path) -> list:
    """The firing records after '*END*', in file order (an .afm without '*END*' has none)."""
    lines = Path(path).read_bytes().decode("latin-1").splitlines()
    try:
        end = next(i for i, ln in enumerate(lines) if ln.strip().upper() == "*END*")
    except StopIteration:
        return []
    out: list = []
    for ln in lines[end + 1:]:
        m = _RECORD.match(ln)
        if m:
            out.append(Firing(int(m["bottle"]), int(m["position"]), " ".join(m["time"].split()),
                              m["status"].strip(), int(m["scan"])))
        elif _LOOSE.match(ln):  # a record in a layout this pattern does not know: keep it, count it usable
            parts = ln.split()
            out.append(Firing(int(parts[0]), int(parts[1]), "", "unparsed", 1))
        elif out and ln.startswith((" ", "\t")):
            out[-1].data_lines.append(ln)
    return out


def usable_firing_count(path) -> int:
    return sum(f.usable for f in read_afm(path))


def describe_unusable(path) -> str:
    """One line on why an .afm with records has no usable firing (empty if it has one, or has none at all)."""
    fs = read_afm(path)
    if not fs or any(f.usable for f in fs):
        return ""
    statuses = sorted({f.status for f in fs})
    times = sorted({f.time for f in fs})
    when = f"all at {times[0]}" if len(times) == 1 else f"{times[0]} to {times[-1]}"
    return (f"{len(fs)} firing record(s), none usable: status {', '.join(repr(s) for s in statuses)}, {when}, "
            f"no scan data")
