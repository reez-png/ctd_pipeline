"""Command-line options for step01, so a script can choose the cruise without editing the file.

Editing CRUISE_ID, APPLY_BOTTLES and RUN_SBE_COMMANDS in step01 stays the normal way to run it. A scripted run
(the sandbox reprocess job) passes them instead:

    python step01_run_sbe_processing_v2.py --cruise P45_06 --no-bottles --run

With no options every value comes from the file, so a run from PyCharm is unchanged. Options this parser does
not know (such as a Jupyter kernel's) are ignored.
"""
from __future__ import annotations

import argparse
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence

# A cruise ID becomes a folder name under cruises/, so only letters, digits and underscores are allowed:
# nothing that could point outside that folder (no slashes, dots or drive letters).
_CRUISE_ID = re.compile(r"^[A-Za-z0-9_]+$")


@dataclass(frozen=True)
class Step01Options:
    cruise: Optional[str] = None     # None: use CRUISE_ID from the file
    bottles: Optional[bool] = None   # None: use APPLY_BOTTLES from the file
    run_sbe: Optional[bool] = None   # None: use RUN_SBE_COMMANDS from the file

    def any_given(self) -> bool:
        return any(v is not None for v in (self.cruise, self.bottles, self.run_sbe))


def parse_step01_args(argv: Sequence[str]) -> Step01Options:
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--cruise")
    ap.add_argument("--bottles", dest="bottles", action="store_true", default=None)
    ap.add_argument("--no-bottles", dest="bottles", action="store_false")
    ap.add_argument("--run", dest="run_sbe", action="store_true", default=None)
    ap.add_argument("--dry-run", dest="run_sbe", action="store_false")
    ns, _unknown = ap.parse_known_args(list(argv))
    if ns.cruise is not None and not _CRUISE_ID.match(ns.cruise):
        raise SystemExit(f"--cruise {ns.cruise!r}: use letters, digits and underscores only, e.g. P45_06")
    return Step01Options(cruise=ns.cruise, bottles=ns.bottles, run_sbe=ns.run_sbe)


def check_cruise_folder(cruises_root: Path, cruise: str) -> Path:
    """The cruise's folder, which must already exist (a misspelled ID would otherwise create nothing useful)."""
    d = Path(cruises_root) / cruise
    if not d.is_dir():
        known = sorted(p.name for p in Path(cruises_root).iterdir() if p.is_dir() and not p.name.startswith("_")) \
            if Path(cruises_root).is_dir() else []
        raise SystemExit(f"No cruise folder {d}. Cruises here: {', '.join(known) or 'none'}")
    return d
