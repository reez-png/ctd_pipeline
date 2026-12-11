"""Check Sea-Bird PSA settings that the pipeline depends on, before step01 runs.

The 1 s Bin Average must keep every second (`ExcludeMarkedBad` 0): the SUNA merge and step03 match frames to the
1 s record by time. Between 26 Sep and 27 Oct 2026 `08d_binavg_1s_full.psa` was saved with "Exclude scans marked
bad" ticked and 2 scans per bin; P45_07 (27 Oct), P45_08 (9 Dec) and the Dec 2026 P45_06 rerun were binned so,
leaving holes across moving stretches, and step03 gave frames pressures from seconds minutes away. The 1 m down-cast
must exclude them (`ExcludeMarkedBad` 1): Loop Edit's flags remove the up-cast and the loops. The expected values
are docs/PROCESSING_PARAMETERS.md's.
"""
from __future__ import annotations

import re
from pathlib import Path

EXPECTED = {
    "08d_binavg_1s_full.psa": {"ExcludeMarkedBad": "0", "MinScansPerBin": "1"},
    "08b_binavg_1m_down.psa": {"ExcludeMarkedBad": "1"},
}
_VALUE = re.compile(r'<(\w+)\s+value="([^"]*)"')


def psa_values(path: Path) -> dict:
    """{element name: value} for every `<Name value="..."/>` line of a PSA (the first occurrence of each name)."""
    out: dict = {}
    for name, val in _VALUE.findall(Path(path).read_text(encoding="latin-1", errors="replace")):
        out.setdefault(name, val)
    return out


def check(psa_root: Path, expected: dict = EXPECTED) -> list:
    """Problems, as text, for each expected setting that differs; [] when all agree. A PSA that is absent is not
    reported here (step01's own validation reports missing PSAs)."""
    problems = []
    root = Path(psa_root)
    for name, want in expected.items():
        hits = sorted(root.rglob(name)) if root.exists() else []
        if not hits:
            continue
        have = psa_values(hits[0])
        for key, val in want.items():
            if have.get(key) != val:
                problems.append(f"{hits[0].name}: {key} = {have.get(key)!r}, expected {val!r}")
    return problems
