"""Blank the File Setup fields a Sea-Bird .psa freezes when it is saved in the GUI.

A PSA saved after a test run in SBE Data Processing keeps that run's input folder, output folder, output file and
name append. step01 passes its own input, output folder and output file on the command line (/i, /o, /f), and
the manual says command-line parameters override the .psa, but the name append is not one of them unless /a is
given: "SBE Data Processing adds Name append to (each) output file name, before .cnv extension". On P45_08 a
bottle PSA saved with name append ``_test`` made DatCnv write ``<cast>_test.cnv`` and ``<cast>_test.ros``.

step01 calls :func:`blank_output_fields` on its working copies only, so the PSAs in ``psa/`` stay as saved.
"""
from __future__ import annotations

import re
from typing import Dict, Tuple

# The File Setup fields that only ever hold run-specific paths or names. Every one is supplied on step01's
# command line (/i, /o, /f) or must be empty (name append).
OUTPUT_FIELDS = ("InputDir", "OutputDir", "OutputFile", "NameAppend")


def blank_output_fields(text: str, fields=OUTPUT_FIELDS) -> Tuple[str, Dict[str, str]]:
    """Return ``text`` with ``<Field value="..."/>`` emptied for each field, and the values that were removed.

    Only the first occurrence of each field is changed (File Setup holds one of each); fields already empty are not
    reported.
    """
    removed: Dict[str, str] = {}
    for field in fields:
        pattern = re.compile(rf'(<{field}\s+value=")([^"]*)(")')
        m = pattern.search(text)
        if m is None or m.group(2) == "":
            continue
        removed[field] = m.group(2)
        text = text[: m.start(2)] + text[m.end(2):]
    return text, removed
