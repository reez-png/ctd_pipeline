"""
step01_run_sbe_processing_v2.py

Script version of the step01 notebook, for PyCharm Community Edition.
Runs the official Sea-Bird SBE Data Processing modules to produce L1 + L2 products.

HOW TO RUN
  1. Edit the USER SETTINGS section below (CRUISE_ID, paths, RUN_SBE_COMMANDS).
  2. Keep RUN_SBE_COMMANDS = False for a dry run first (writes the command plan only,
     launches no Sea-Bird binary).
  3. Right-click in the editor -> Run, or use the green play button.
  4. Inspect printed tables and the files in <cruise>/_audit, then set RUN_SBE_COMMANDS = True
     and run again to actually process.

  From a terminal or a script, the same three settings can be passed instead of edited:
     python step01_run_sbe_processing_v2.py --cruise P45_06 [--bottles | --no-bottles] [--dry-run | --run]
  Anything not passed keeps its value from this file (suncat.sbe.run_options).

Flat top-to-bottom script: settings and helpers are at module level, identical scoping to the notebook.
"""


from __future__ import annotations

import hashlib
import json
import os
import sys
import re
import shutil
import stat
import subprocess
import sys
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd




# ==========================================================================
# Step 1. Run official Sea-Bird SBE Data Processing from Python (v2)
# ==========================================================================


# ==========================================================================
# Shared XMLCON mode for the April 2026 casts
# ==========================================================================


# ==========================================================================
# 1. User settings
# ==========================================================================

from pathlib import Path

# ===========================================================================
# 1. Project + cruise paths  (v2 = cruise-centric L0/L1/L2/L3)
# ===========================================================================
# make the repo root importable, so project_paths resolves from any folder
try:
    _anchor = Path(__file__).resolve()
except NameError:
    _anchor = Path.cwd()
for _p in (_anchor, *_anchor.parents):
    if (_p / "project_paths.py").exists():
        sys.path.insert(0, str(_p)); break
from project_paths import project_root, find_xmlcon, product_dir
try:                                                   # Section's start rule (suncat.section)
    from suncat.section import final_descent_start
except ImportError:                                    # suncat not installed: use the copy in the repo
    sys.path.insert(0, str(Path(_p) / "src"))
    from suncat.section import final_descent_start
from suncat.sbe.run_options import parse_step01_args, check_cruise_folder

# Options from the command line (suncat.sbe.run_options). With none given, the values set in this file apply.
_CLI = parse_step01_args(sys.argv[1:])

CTD_ROOT     = project_root()
PSA_ROOT     = CTD_ROOT / "psa"
CRUISES_ROOT = CTD_ROOT / "cruises"

# The cruise being processed. 05 = December 2025, 06 = April 2026.
CRUISE_ID  = "P45_08"
if _CLI.cruise:                                        # --cruise overrides the line above
    CRUISE_ID = _CLI.cruise
CRUISE_DIR = check_cruise_folder(CRUISES_ROOT, CRUISE_ID)

# --- Product folders for this cruise ----------------------------------------
# Resolved by name from the layout registry (project_paths.PRODUCTS, docs/DATA_LEVELS.md), so they
# follow ACTIVE_LAYOUT. The variable names keep their historical level prefixes for now.
L0_CTD_ROOT  = product_dir(CRUISE_ID, "ctd_raw")
L0_SUNA_ROOT = product_dir(CRUISE_ID, "suna_raw")
L1_CTD_ROOT  = product_dir(CRUISE_ID, "ctd_datcnv")
L1_SUNA_ROOT = product_dir(CRUISE_ID, "suna_l1")
L2_SUNA_ROOT = product_dir(CRUISE_ID, "suna_l2")

# --- SBE stage folders: one folder per stage ---------------------------------
L2_FILTER  = product_dir(CRUISE_ID, "ctd_filter")
L2_ALIGN   = product_dir(CRUISE_ID, "ctd_align")
L2_CELLTM  = product_dir(CRUISE_ID, "ctd_celltm")
L2_SECTION = product_dir(CRUISE_ID, "ctd_section")
L2_LOOP    = product_dir(CRUISE_ID, "ctd_loopedit")
L2_DERIVED = product_dir(CRUISE_ID, "ctd_derived")
L2_1M_DOWN = product_dir(CRUISE_ID, "ctd_grid_1m_down")
L2_1S      = product_dir(CRUISE_ID, "ctd_1s")
L2_BOTTLE  = product_dir(CRUISE_ID, "ctd_bottle")

# Raw input + audit output for this run.
RAW_INPUT_ROOT = L0_CTD_ROOT
OUTPUT_ROOT    = CRUISE_DIR / "_audit"

# Calibration: shared metadata/calibration/ first, per-cruise fallback.
USER_SUPPLIED_XMLCON = find_xmlcon(cruise_id=CRUISE_ID, filename="19-8460.xmlcon")
CALIBRATION_ROOT     = USER_SUPPLIED_XMLCON.parent

# ===========================================================================
# 2. Sea-Bird installation + no-space working folder
# ===========================================================================
SBE_BIN_DIR = Path(r"C:\Program Files (x86)\Sea-Bird\SBEDataProcessing-Win32")
# 64-bit install alternative:
# SBE_BIN_DIR = Path(r"C:\Program Files\Sea-Bird\SBEDataProcessing-Win32")

# Short, space-free staging folder. Kept inside the project in v2 so the whole
# pipeline is self-contained; still has no spaces, which is what SBE needs.
SBE_WORK_ROOT        = CTD_ROOT / "_sbe_work"
SBE_WORK_PSA_ROOT    = SBE_WORK_ROOT / "sbe_psa"
SBE_WORK_RAW_ROOT    = SBE_WORK_ROOT / "raw"
SBE_WORK_OUTPUT_ROOT = SBE_WORK_ROOT / "sbe_outputs"

# ===========================================================================
# 3. File patterns
# ===========================================================================
RAW_FILE_PATTERNS = ["*.hex", "*.HEX"]
CONFIG_FILE_PATTERNS = ["*.xmlcon", "*.XMLCON", "*.con", "*.CON"]

# ===========================================================================
# 4. Config-matching behaviour (one shared xmlcon for the batch)
# ===========================================================================
USE_ORIGINAL_USER_XMLCON_FOR_COMMAND = True
SEARCH_WHOLE_RAW_TREE_FOR_CONFIG = False
BORROW_MISSING_XMLCON = False
CREATE_CAST_CONFIG_ALIAS = False
XMLCON_VALIDATION_REQUIRED = True

# ===========================================================================
# 5. Optional / gated modules
#    Canonical run now follows the Amala-approved chain:
#      DatCnv -> Filter -> AlignCTD -> CellTM -> Section(python) -> LoopEdit -> Derive
# ===========================================================================
APPLY_WILDEDIT = False   # Despike (Sea-Bird manual). Left off; not in the agreed chain.
APPLY_CELLTM   = True    # Cell Thermal Mass. ON in the agreed chain (after Align).
APPLY_FILTER   = True    # Low-pass filter (P 1.0 s, T+C 0.5 s). ON, BEFORE Align.
APPLY_SECTION  = True    # Python Section: remove leading soak + equilibration dip before Loop Edit.

# --- Shallow-cast handling (Leah, Oct 2026) --------------------------------
# A cast whose max pressure is below SHALLOW_CAST_MAX_DB is treated gently so short shelf casts
# (especially on P45_07) are not gutted:
#   1. Loop Edit uses fixed minimum velocity (06b) instead of percent-of-mean (06a). Percent-of-mean
#      is unstable when the mean descent speed is low/variable on a short cast and over-flags the normal
#      slow descent; fixed min velocity flags only genuine stalls/reversals (heave).
#   2. Section reports a shallow cast whose start is deeper than SECTION_SHALLOW_FLOOR_DB (until Dec 2026 it
#      moved the start to the first such crossing, which on casts with a soak lay before the soak).
# Both are gated on the cast's own max pressure, so deep casts are completely unchanged.
SHALLOW_CAST_MAX_DB      = 35.0                      # "shallow" if max pressure < this (dbar ~ m)
SHALLOW_LOOPEDIT_PSA     = "06b_loopedit_fixedmin.psa"
SECTION_SHALLOW_FLOOR_DB = 5.0                       # on shallow casts, a start deeper than this is reported

# --- Bottle mode (auto-fire module) ----------------------------------------
# OFF for cruises without .afm files (e.g. P45_06: Niskins fired on the move, no
# auto-fire log). Turn ON for P45_07 and later, where each cast has a matching
# .afm (Auto-Fire Module) file.
# When ON, DatCnv runs in "create both data and bottle file" mode with scan-range
# source = Auto-Fire Module (.afm), producing <cast>.cnv (profile) AND <cast>.ros
# (CTD data at each bottle firing). The profile chain is unchanged either way.
APPLY_BOTTLES      = True   # <-- the toggle: with-afm (True) vs without-afm (False)
if _CLI.bottles is not None:                           # --bottles / --no-bottles override the line above
    APPLY_BOTTLES = _CLI.bottles
RUN_BOTTLE_SUMMARY = True    # when APPLY_BOTTLES, also run Bottle Summary (.ros -> .btl);
                            # skipped gracefully (keeping .ros) if 10_bottlesum.psa is absent
AFM_FILE_PATTERNS  = ["*.afm", "*.AFM"]

# ===========================================================================
# 6. Run-mode safety switches
# ===========================================================================
TEST_SINGLE_CAST_ONLY = False
TEST_CAST_ID = "P45_06_CTD_01"

RUN_SBE_COMMANDS = False          # dry run first; flip to True after log looks right
if _CLI.run_sbe is not None:                           # --run / --dry-run override the line above
    RUN_SBE_COMMANDS = _CLI.run_sbe
if _CLI.any_given():
    print(f"[step01] from the command line: CRUISE_ID={CRUISE_ID}, APPLY_BOTTLES={APPLY_BOTTLES}, "
          f"RUN_SBE_COMMANDS={RUN_SBE_COMMANDS}, project root {CTD_ROOT}")
STOP_ON_ERROR = False
CLEAN_WORK_FOLDER_FIRST = True

# If the work folder cannot be cleared at the start of a run because a leftover Sea-Bird module from an
# earlier run is still holding a file open (the usual cause of the _sbe_work_<timestamp> fallback folders
# piling up), force-terminate those *W.exe module processes and retry the clean, instead of spawning a
# fresh timestamped folder every run. Windows only; set False to keep the old spawn-a-new-folder behaviour.
KILL_STALE_SBE_ON_LOCK = True
# Also delete any leftover _sbe_work_<timestamp> folders from past runs at startup, so they do not
# accumulate and eat disk.
SWEEP_OLD_WORK_FOLDERS = True

# Hard time limit per SBE module call. If a module hangs (e.g. it popped a modal
# dialog and is waiting for a click that will never come via /s), it is killed
# instead of hanging forever and leaving an orphaned process holding the input
# file open. 600 s is far more than any single cast needs.
MODULE_TIMEOUT_SECONDS = 600

# ASCII export is optional in v2. The SUNA merge (step02) reads the 1 s CNV
# directly, so ASCII Out is only needed if you also want semicolon .asc copies.
RUN_ASCII_OUT = False

# Run modules from the input file's own folder using local (basename) args.
RUN_FROM_INPUT_FILE_FOLDER = True
USE_LOCAL_INPUT_AND_CONFIG_NAMES = True
COPY_INPUT_FILES_TO_CAST_FOLDER = True

print("CRUISE_ID           :", CRUISE_ID)
print("RAW_INPUT_ROOT (L0) :", RAW_INPUT_ROOT)
print("L1 readable CNV     :", L1_CTD_ROOT)
print("L2 derived (hub)    :", L2_DERIVED)
print("L2 1 m down         :", L2_1M_DOWN)
print("L2 1 s full         :", L2_1S)
print("Audit               :", OUTPUT_ROOT)
print("APPLY_WILDEDIT / CELLTM / FILTER:", APPLY_WILDEDIT, APPLY_CELLTM, APPLY_FILTER)


# ==========================================================================
# 2. Define the Sea-Bird module sequence and branch products
# ==========================================================================

# ===========================================================================
# LINEAR SEQUENCE  (Amala-approved chain)
#   DatCnv -> Filter -> AlignCTD -> CellTM -> Section(python) -> LoopEdit -> Derive
#
#   DatCnv writes the readable full-cast CNV to L1/CTD (no binning).
#   Filter (P 1.0 s, T+C 0.5 s) runs BEFORE Align. CellTM runs AFTER Align.
#   Section is a NON-SBE Python step ("processor": "python_section"): it removes
#   the leading surface soak + equilibration dip and keeps downcast + upcast, so
#   LoopEdit's running-max pressure rule is not poisoned by the dip. Downcast
#   selection is deferred to Bin Average. Every L2 module writes into an
#   L2/CTD/<process>/ folder. WildEdit is left out of the canonical chain.
# ===========================================================================
# DatCnv PSA depends on bottle mode: bottles -> "create both + AFM" PSA (auto-derived
# from the profile PSA at preflight), else the plain profile PSA.
DATCNV_PSA = "01_datcnv_bottles.psa" if APPLY_BOTTLES else "01_datcnv.psa"

LINEAR_MODULE_SEQUENCE = [
    {
        "name": "01_datcnv",
        "description": "Data Conversion from raw Sea-Bird hex to engineering/oceanographic units (L1 readable full cast)",
        "exe": "DatCnvW.exe",
        "psa": DATCNV_PSA,
        "psa_candidates": [DATCNV_PSA, "01_datcnv.psa"],
        "enabled": True,
        "input_kind": "raw",
        "output_folder": L1_CTD_ROOT,                 # <-- L1, not OUTPUT_ROOT
        "output_suffix": ".cnv",                      # readable full cast, plain stem
        "needs_config": True,
        "extra_args": [],
    },
    {
        "name": "02_filter",
        "description": "Low-pass filter BEFORE Align (P 1.0 s Filter A; T + C 0.5 s Filter B)",
        "exe": "FilterW.exe",
        "psa": "05_filter.psa",                       # existing PSA filename kept
        "enabled": APPLY_FILTER,                      # ON in the agreed chain
        "input_kind": "previous",
        "output_folder": L2_FILTER,                   # <-- product "ctd_filter"
        "output_suffix": "_filt.cnv",
        "needs_config": False,
        "extra_args": [],
    },
    {
        "name": "03_alignctd",
        "description": "Align CTD sensor timing (T +0.575 s, C 0 s, O2 +5 s) - reduces salinity/oxygen spiking",
        "exe": "AlignCTDW.exe",
        "psa": "02_alignctd.psa",                     # existing PSA filename kept
        "enabled": True,
        "input_kind": "previous",
        "output_folder": L2_ALIGN,                    # <-- product "ctd_align"
        "output_suffix": "_al.cnv",
        "needs_config": False,
        "extra_args": [],
    },
    {
        "name": "04_celltm",
        "description": "Correct conductivity cell thermal mass (after Align)",
        "exe": "CellTMW.exe",
        "psa": "04_celltm.psa",
        "enabled": APPLY_CELLTM,                      # ON in the agreed chain
        "input_kind": "previous",
        "output_folder": L2_CELLTM,                   # <-- product "ctd_celltm"
        "output_suffix": "_ctm.cnv",
        "needs_config": False,
        "extra_args": [],
    },
    {
        "name": "05_section",
        "description": "Python Section: remove leading surface soak + equilibration dip, keep downcast + upcast (before LoopEdit)",
        "processor": "python_section",                # NON-SBE step handled in Python
        "exe": "",
        "psa": None,
        "enabled": APPLY_SECTION,
        "input_kind": "previous",
        "output_folder": L2_SECTION,                  # <-- product "ctd_section"
        "output_suffix": "_sec.cnv",
        "needs_config": False,
        "extra_args": [],
    },
    {
        "name": "06_loopedit",
        "description": "Mark pressure reversals and slow movement loops (percent of mean speed, minV 0.10 m/s)",
        "exe": "LoopEditW.exe",
        "psa": "06a_loopedit_percentmean.psa",        # percent-of-mean, minV 0.10 (our default)
        "psa_candidates": ["06a_loopedit_percentmean.psa", "06_loopedit.psa"],
        "enabled": True,
        "input_kind": "previous",
        "output_folder": L2_LOOP,                     # <-- product "ctd_loopedit"
        "output_suffix": "_loop.cnv",
        "needs_config": False,
        "extra_args": [],
    },
    {
        "name": "07_derive",
        "description": "Derive oceanographic variables (salinity, density, etc.) - unbinned hub",
        "exe": "DeriveW.exe",
        "psa": "07_derive.psa",
        "enabled": True,
        "input_kind": "previous",
        "output_folder": L2_DERIVED,                  # <-- product "ctd_derived"
        "output_suffix": "_der.cnv",
        "needs_config": False,
        "extra_args": [],
    },
]

# ===========================================================================
# BIN AVERAGE BRANCHES
#   Both read the SAME derived unbinned CNV. Canonical v2 set = 2 products.
# ===========================================================================
BINAVG_BRANCHES = [
    {
        "name": "08b_binavg_1m_down",
        "description": "1 m depth-bin average, downcast only (science profiles, slide 6)",
        "exe": "BinAvgW.exe",
        "psa": "08b_binavg_1m_down.psa",
        "enabled": True,
        "input_kind": "derived_unbinned",
        "output_folder": L2_1M_DOWN,                  # <-- product "ctd_grid_1m_down"
        "output_suffix": "_1m_down.cnv",
        "needs_config": False,
        "extra_args": [],
    },
    {
        "name": "08d_binavg_1s_full",
        "description": "1 s time-bin average, full cast for SUNA matching (slide 7)",
        "exe": "BinAvgW.exe",
        "psa": "08d_binavg_1s_full.psa",
        "enabled": True,
        "input_kind": "derived_unbinned",
        "output_folder": L2_1S,                       # <-- product "ctd_1s"
        "output_suffix": "_1s.cnv",
        "needs_config": False,
        "extra_args": [],
    },
]

# ===========================================================================
# ASCII BRANCHES (optional; only if RUN_ASCII_OUT = True)
#   Semicolon-separated, header labels on, time conversion on.
# ===========================================================================
ASCII_BRANCHES = [
    {
        "name": "09b_asciiout_1m_down",
        "description": "ASCII export of 1 m downcast CNV",
        "exe": "ASCII_OutW.exe",
        "psa": "09_asciiout_semicolon.psa",
        "psa_candidates": ["09b_asciiout_1m_down.psa", "09_asciiout_semicolon.psa", "09_asciiout.psa"],
        "enabled": RUN_ASCII_OUT,
        "input_folder": L2_1M_DOWN,
        "output_folder": L2_1M_DOWN / "asc_semicolon",
        "input_suffix": "_1m_down.cnv",
        "output_suffix": "_1m_down_ascii.asc",
        "needs_config": False,
        "extra_args": [],
    },
    {
        "name": "09d_asciiout_1s_full",
        "description": "ASCII export of 1 s full cast CNV for SUNA matching",
        "exe": "ASCII_OutW.exe",
        "psa": "09_asciiout_semicolon.psa",
        "psa_candidates": ["09d_asciiout_1s_full.psa", "09_asciiout_semicolon.psa", "09_asciiout.psa"],
        "enabled": RUN_ASCII_OUT,
        "input_folder": L2_1S,
        "output_folder": L2_1S / "asc_semicolon",
        "input_suffix": "_1s.cnv",
        "output_suffix": "_1s_ascii.asc",
        "needs_config": False,
        "extra_args": [],
    },
]

# ===========================================================================
# BOTTLE BRANCH (only when APPLY_BOTTLES). Reads the .ros that DatCnv wrote in
# "create both" mode and summarises it to a .btl (mean/sd per bottle firing).
# Bottle Summary needs its own PSA; if 10_bottlesum.psa is absent we skip it
# gracefully (the .ros is still produced) rather than failing preflight.
# ===========================================================================
_BOTTLESUM_PSA_PRESENT = bool(list(PSA_ROOT.rglob("10_bottlesum.psa"))) if PSA_ROOT.exists() else False
if APPLY_BOTTLES and RUN_BOTTLE_SUMMARY and not _BOTTLESUM_PSA_PRESENT:
    print("NOTE: APPLY_BOTTLES is on but 10_bottlesum.psa was not found in psa/.")
    print("      Bottle mode will still produce <cast>.cnv and <cast>.ros; the .btl summary")
    print("      is skipped until you build 10_bottlesum.psa in the Bottle Summary GUI.")

BOTTLE_BRANCHES = [
    {
        "name": "10_bottlesum",
        "description": "Bottle Summary: summarise the .ros bottle-fire scans to a .btl (for sample matching)",
        "exe": "BottleSumW.exe",
        "psa": "10_bottlesum.psa",
        "enabled": APPLY_BOTTLES and RUN_BOTTLE_SUMMARY and _BOTTLESUM_PSA_PRESENT,
        "input_folder": L1_CTD_ROOT,                  # DatCnv writes <cast>.ros beside the .cnv
        "input_suffix": ".ros",
        "output_folder": L2_BOTTLE,                   # <-- product "ctd_bottle"
        "output_suffix": ".btl",
        "needs_config": False,
        "extra_args": [],
    },
]

# MODULE_SEQUENCE is kept for validation, PSA copying, summaries and reports.
MODULE_SEQUENCE = LINEAR_MODULE_SEQUENCE + BINAVG_BRANCHES + ASCII_BRANCHES + BOTTLE_BRANCHES

FINAL_LINEAR_MODULE_NAME = "07_derive"

# ## 2B. Normalize Sea-Bird module records
#
# This cell makes the module dictionaries compatible with the no-space working
# folder functions. It adds `psa_canonical` automatically from the existing
# `psa` value and keeps branch modules in the same validation table.

from pathlib import Path

def normalize_module_record(module: dict) -> dict:
    """
    Return a safe copy of one Sea-Bird module dictionary.
    """
    m = dict(module)

    # Non-SBE Python steps (e.g. Section) carry no exe or PSA. Give them empty
    # canonicals so they pass through validation/PSA copying without a KeyError.
    is_python = bool(m.get("processor"))

    if "psa_canonical" not in m:
        if is_python:
            m["psa_canonical"] = ""
        elif m.get("psa"):
            m["psa_canonical"] = Path(m["psa"]).name
        elif m.get("psa_file"):
            m["psa_canonical"] = Path(m["psa_file"]).name
        else:
            raise KeyError(
                "Each module must have either 'psa', 'psa_file', 'psa_canonical', or 'processor'. "
                f"Problem module: {m}"
            )

    if "psa_candidates" not in m:
        m["psa_candidates"] = [m["psa_canonical"]] if m["psa_canonical"] else []
    elif m["psa_canonical"] and m["psa_canonical"] not in m["psa_candidates"]:
        m["psa_candidates"] = [m["psa_canonical"], *list(m["psa_candidates"])]

    if "exe_canonical" not in m:
        if "exe" in m:
            m["exe_canonical"] = Path(m["exe"]).name
        elif "exe_file" in m:
            m["exe_canonical"] = Path(m["exe_file"]).name
        else:
            m["exe_canonical"] = ""

    m.setdefault("enabled", True)
    m.setdefault("needs_config", False)
    m.setdefault("extra_args", [])
    return m


def expected_enabled_modules() -> list:
    """
    Return enabled Sea-Bird modules with normalized key names.
    """
    return [
        normalize_module_record(module)
        for module in MODULE_SEQUENCE
        if module.get("enabled", True)
    ]


def enabled_linear_modules() -> list:
    return [
        normalize_module_record(module)
        for module in LINEAR_MODULE_SEQUENCE
        if module.get("enabled", True)
    ]


def enabled_binavg_branches() -> list:
    return [
        normalize_module_record(module)
        for module in BINAVG_BRANCHES
        if module.get("enabled", True)
    ]


def enabled_ascii_branches() -> list:
    return [
        normalize_module_record(module)
        for module in ASCII_BRANCHES
        if module.get("enabled", True)
    ]


def enabled_bottle_branches() -> list:
    return [
        normalize_module_record(module)
        for module in BOTTLE_BRANCHES
        if module.get("enabled", True)
    ]


module_check = pd.DataFrame(
    [
        {
            "name": m.get("name", ""),
            "exe": m.get("exe", ""),
            "psa_canonical": m.get("psa_canonical", ""),
            "psa_candidates": "; ".join(m.get("psa_candidates", [])),
            "output_folder": str(m.get("output_folder", "")),
            "output_suffix": m.get("output_suffix", ""),
            "input_suffix": m.get("input_suffix", ""),
            "enabled": m.get("enabled", True),
        }
        for m in expected_enabled_modules()
    ]
)

print(module_check)

assert "psa_canonical" in expected_enabled_modules()[0], "psa_canonical was not created."
print("Module records normalized successfully.")


# ==========================================================================
# 3. Helper functions
# ==========================================================================


def safe_name(value: str) -> str:
    """Make a safe file or folder name."""
    value = str(value)
    for bad in ['<', '>', ':', '"', '/', '\\', '|', '?', '*']:
        value = value.replace(bad, "_")
    value = "_".join(value.split()).strip("_")
    return value or "unnamed"


def require_folder(path: Path, label: str) -> None:
    """Raise a clear error if a required folder is missing."""
    if not path.exists():
        raise FileNotFoundError(f"{label} folder does not exist:\n{path}")
    if not path.is_dir():
        raise NotADirectoryError(f"{label} path exists but is not a folder:\n{path}")


def ensure_folder(path: Path) -> Path:
    """Create a folder if needed and return it."""
    path.mkdir(parents=True, exist_ok=True)
    return path


def ensure_no_spaces(path: Path, label: str) -> None:
    """SeaBird command-line path arguments should not contain spaces."""
    if " " in str(path):
        raise ValueError(
            f"{label} contains a space:\n  {path}\n\n"
            "SeaBird command-line modules often fail with quoted paths. "
            "Use the short working folder under C:\\sbe_work for command arguments."
        )


def find_executable(exe_name: str) -> Path:
    """Find a SeaBird executable inside the SBE Data Processing folder."""
    from suncat.sbe.resolve import find_executable as _find
    return _find(exe_name, SBE_BIN_DIR)


def resolve_psa_for_module(module: Dict[str, Any]) -> Path:
    """Resolve the best PSA file for a module using the candidate names."""
    from suncat.sbe.resolve import resolve_psa
    return resolve_psa(module, PSA_ROOT)


# expected_enabled_modules() is defined in Section 2B. Do not redefine it here.

def module_output_file_for_cast(module: Dict[str, Any], cast_id: str) -> str:
    """Build the expected output filename for one module and cast."""
    from suncat.sbe.resolve import module_output_file
    return module_output_file(module, cast_id)


def validate_module_sequence(module_sequence: List[Dict[str, Any]]) -> pd.DataFrame:
    """Validate executables, PSA files and output names before processing."""
    records = []

    for step_number, module in enumerate(module_sequence, start=1):
        module = normalize_module_record(module)
        name = module.get("name", "")
        enabled = bool(module.get("enabled", True))
        exe_name = module.get("exe", "")
        canonical_psa = module.get("psa_canonical", "")
        output_folder = module.get("output_folder", "")
        output_suffix = module.get("output_suffix", "")
        input_suffix = module.get("input_suffix", "")

        if not enabled:
            records.append({
                "step": step_number,
                "name": name,
                "enabled": False,
                "exe": exe_name,
                "exe_found": None,
                "exe_path": "",
                "canonical_psa": canonical_psa,
                "selected_psa_found": None,
                "selected_psa_path": "",
                "output_folder": str(output_folder),
                "output_suffix": output_suffix,
                "input_suffix": input_suffix,
                "status": "SKIPPED_DISABLED",
            })
            continue

        status_parts = []
        exe_path: Optional[Path] = None
        selected_psa: Optional[Path] = None
        is_python = bool(module.get("processor"))

        if is_python:
            # Non-SBE Python step: no exe, no PSA to resolve.
            if not output_folder:
                status_parts.append("MISSING_OUTPUT_FOLDER")
            if not output_suffix:
                status_parts.append("MISSING_OUTPUT_SUFFIX")
            status = "OK (python step)" if not status_parts else " | ".join(status_parts)
            records.append({
                "step": step_number,
                "name": name,
                "enabled": True,
                "exe": f"(python:{module.get('processor')})",
                "exe_found": True,
                "exe_path": "",
                "canonical_psa": "",
                "selected_psa_found": True,
                "selected_psa_path": "",
                "output_folder": str(output_folder),
                "output_suffix": output_suffix,
                "input_suffix": input_suffix,
                "status": status,
            })
            continue

        try:
            exe_path = find_executable(exe_name)
        except Exception:
            status_parts.append("MISSING_EXECUTABLE")

        try:
            selected_psa = resolve_psa_for_module(module)
        except Exception:
            status_parts.append("MISSING_PSA")

        if not output_folder:
            status_parts.append("MISSING_OUTPUT_FOLDER")
        if not output_suffix:
            status_parts.append("MISSING_OUTPUT_SUFFIX")

        status = "OK" if not status_parts else " | ".join(status_parts)

        records.append({
            "step": step_number,
            "name": name,
            "enabled": True,
            "exe": exe_name,
            "exe_found": exe_path is not None,
            "exe_path": str(exe_path) if exe_path else "",
            "canonical_psa": canonical_psa,
            "selected_psa_found": selected_psa is not None,
            "selected_psa_path": str(selected_psa) if selected_psa else "",
            "output_folder": str(output_folder),
            "output_suffix": output_suffix,
            "input_suffix": input_suffix,
            "status": status,
        })

    validation_df = pd.DataFrame(records)
    _ok = validation_df["status"].astype(str).str.startswith("OK")  # "OK" or "OK (python step)"
    problems = validation_df[(validation_df["enabled"] == True) & (~_ok)]

    if not problems.empty:
        print(validation_df)
        raise FileNotFoundError(
            "One or more Sea-Bird processing requirements are missing.\n\n"
            "Check the validation table above before running the batch processor."
        )

    return validation_df



def validate_processing_setup() -> pd.DataFrame:
    """Run all setup validation checks before batch processing."""
    require_folder(RAW_INPUT_ROOT, "Raw input")
    require_folder(PSA_ROOT, "PSA setup")
    require_folder(SBE_BIN_DIR, "SBE executable")
    ensure_folder(OUTPUT_ROOT)
    ensure_folder(L1_CTD_ROOT)
    ensure_folder(L2_DERIVED)

    for module in expected_enabled_modules():
        output_folder = module.get("output_folder")
        if output_folder:
            ensure_folder(Path(output_folder))

    return validate_module_sequence(MODULE_SEQUENCE)


def find_files_by_patterns(root: Path, patterns: List[str]) -> List[Path]:
    """Find files matching any pattern inside a folder."""
    require_folder(root, "Search root")
    files: List[Path] = []
    for pattern in patterns:
        files.extend(root.rglob(pattern))
    return sorted(set(files))




def is_probably_valid_seabird_config(config_path: Path) -> Tuple[bool, str]:
    """
    Lightweight validation for SeaBird .xmlcon or .con files.

    This does not replace DatCnv's own parser, but it catches common problems before
    DatCnvW opens a blocking popup, such as:
      - wrong file copied with .xmlcon extension;
      - OneDrive placeholder or failed download text;
      - empty or tiny file;
      - plain XML that is not an instrument configuration.
    """
    try:
        if not config_path.exists():
            return False, "file does not exist"
        if not config_path.is_file():
            return False, "path is not a file"

        size = config_path.stat().st_size
        if size < 200:
            return False, f"file is too small to be a normal instrument configuration ({size} bytes)"

        raw = config_path.read_bytes()[:20000]
        text = raw.decode("utf-8", errors="ignore")
        lower = text.lower()

        if "<html" in lower or "<!doctype html" in lower:
            return False, "file looks like HTML, not a SeaBird instrument configuration"
        if "onedrive" in lower and "instrument" not in lower:
            return False, "file may be a cloud placeholder or sync message, not an instrument configuration"
        if "not found" in lower and "instrument" not in lower:
            return False, "file content looks like an error message"

        # SeaBird XMLCON files usually contain instrument/configuration/sensor/calibration tags.
        xmlcon_tokens = [
            "sbe_instrumentconfiguration",
            "instrumentconfiguration",
            "instrument configuration",
            "sensorarray",
            "calibrationcoefficients",
            "seabird",
            "sea-bird",
            "sbe 19",
            "sbe19",
            "sbe 19plus",
            "sbe 25",
            "sbe25",
            "sbe 9",
            "sbe9",
        ]

        # Legacy .con files are text-like and often include instrument and sensor/calibration information.
        con_tokens = [
            "configuration report",
            "instrument type",
            "serial number",
            "temperature sensor",
            "conductivity sensor",
            "pressure sensor",
            "oxygen sensor",
            "calibration",
            "sbe",
            "sea-bird",
        ]

        tokens = xmlcon_tokens + con_tokens
        matched = [tok for tok in tokens if tok in lower]
        if not matched:
            preview = " ".join(text.split()[:40])
            return False, f"no SeaBird configuration markers found. Preview: {preview[:250]}"

        return True, f"passed lightweight validation; matched markers: {', '.join(matched[:5])}"

    except Exception as exc:
        return False, f"could not read config file: {exc!r}"


def validate_or_raise_config(config_path: Path, context: str = "") -> Path:
    """Return config_path if valid enough, otherwise raise a useful error."""
    if not XMLCON_VALIDATION_REQUIRED:
        return config_path

    ok, reason = is_probably_valid_seabird_config(config_path)
    if ok:
        return config_path

    try:
        preview = config_path.read_text(encoding="utf-8", errors="replace")[:1200]
    except Exception:
        preview = "(could not read text preview)"

    message = f"""The selected SeaBird configuration file does not look valid.

Context: {context}
Path: {config_path}
Reason: {reason}

This matches the DatCnv popup pattern: the file exists, but DatCnv does not accept it as a real instrument configuration file.

Fix:
  1. Use the exact .xmlcon or .con exported from SeaBird for this CTD package.
  2. Make sure the file is fully downloaded from OneDrive.
  3. Set USER_SUPPLIED_XMLCON to that valid file if automatic matching picks the wrong one.

Beginning of selected file:
{preview}
"""
    raise ValueError(message)


def auto_find_xmlcon(user_path: Optional[str], hex_path: Path) -> Optional[Path]:
    """
    Find the best SeaBird configuration file for a raw .hex file.

    Safer v10 behavior:
    1. If USER_SUPPLIED_XMLCON or user_path is provided, use only that file.
    2. Prefer same-stem config beside the raw file.
    3. Prefer the only valid config in the raw file folder.
    4. Search the whole raw tree only when SEARCH_WHOLE_RAW_TREE_FOR_CONFIG is True.
    5. Reject files that do not look like real SeaBird .xmlcon or .con files.
    """
    manual = user_path
    if manual is None and "USER_SUPPLIED_XMLCON" in globals() and USER_SUPPLIED_XMLCON is not None:
        manual = str(USER_SUPPLIED_XMLCON)

    if manual:
        p = Path(manual).expanduser()
        if p.exists() and p.suffix.lower() in {".xmlcon", ".con"}:
            return validate_or_raise_config(p.resolve(), context=f"manual config for {hex_path.name}")
        return None

    candidates: List[Path] = []

    # Strongest match: exact same path stem beside the raw file.
    candidates.extend([
        hex_path.with_suffix(".xmlcon"),
        hex_path.with_suffix(".XMLCON"),
        hex_path.with_suffix(".con"),
        hex_path.with_suffix(".CON"),
    ])

    # Same folder configs only. This avoids accidentally taking a bad config from
    # a different cast folder.
    for pattern in ("*.xmlcon", "*.XMLCON", "*.con", "*.CON"):
        candidates.extend(sorted(hex_path.parent.glob(pattern)))

    # Whole raw tree fallback, disabled by default for safety.
    if globals().get("SEARCH_WHOLE_RAW_TREE_FOR_CONFIG", False):
        if "RAW_INPUT_ROOT" in globals() and RAW_INPUT_ROOT.exists():
            for pattern in ("*.xmlcon", "*.XMLCON", "*.con", "*.CON"):
                candidates.extend(sorted(RAW_INPUT_ROOT.rglob(pattern)))

    # Deduplicate while preserving order.
    seen = set()
    unique_candidates = []
    for p in candidates:
        key = str(p).lower()
        if key not in seen:
            seen.add(key)
            unique_candidates.append(p)

    existing = [p for p in unique_candidates if p.exists() and p.suffix.lower() in {".xmlcon", ".con"}]
    if not existing:
        return None

    raw_stem = hex_path.stem.lower()

    valid_candidates: List[Tuple[Path, str]] = []
    invalid_records: List[Dict[str, str]] = []

    for p in existing:
        ok, reason = is_probably_valid_seabird_config(p)
        if ok or not XMLCON_VALIDATION_REQUIRED:
            valid_candidates.append((p.resolve(), reason))
        else:
            invalid_records.append({
                "raw_file": str(hex_path),
                "candidate_config": str(p),
                "reason": reason,
            })

    if invalid_records:
        try:
            pd.DataFrame(invalid_records).to_csv(
                OUTPUT_ROOT / "01_rejected_invalid_config_candidates.csv",
                index=False,
                encoding="utf-8-sig",
            )
        except Exception:
            pass

    if not valid_candidates:
        # Raise on exact same-stem candidate because this is usually what caused
        # the DatCnv popup and should be corrected explicitly.
        exact = [p for p in existing if p.stem.lower() == raw_stem]
        if exact:
            validate_or_raise_config(exact[0].resolve(), context=f"automatic exact-stem match for {hex_path.name}")
        return None

    def score(item: Tuple[Path, str]) -> tuple:
        p, _reason = item
        suffix_score = 0 if p.suffix.lower() == ".xmlcon" else 1
        same_folder_score = 0 if p.parent == hex_path.parent else 1
        same_stem_score = 0 if p.stem.lower() == raw_stem else 1
        loose_stem_score = 0 if (raw_stem in p.stem.lower() or p.stem.lower() in raw_stem) else 1
        return (same_folder_score, same_stem_score, loose_stem_score, suffix_score, len(str(p)))

    return sorted(valid_candidates, key=score)[0][0]

def create_cast_config_alias(source_config: Path, target_raw: Path) -> Path:
    """
    Copy the selected config beside the working raw file using several names.

    This is deliberately redundant because different SeaBird PSA files may remember
    either the original config basename or the cast-specific basename.

    Example:
        C:/sbe_work/raw/J1_15_04_25/J1_15_04_25.hex
        C:/sbe_work/raw/J1_15_04_25/J1_15_04_25.xmlcon
        C:/sbe_work/raw/J1_15_04_25/J1_15_04_25.XMLCON
        C:/sbe_work/raw/J1_15_04_25/J1_15_04_25.con
        C:/sbe_work/raw/J1_15_04_25/J1_15_04_25.CON
        plus the original source filename.
    """
    source_config = validate_or_raise_config(source_config, context=f"before copying config for {target_raw.name}")

    suffix = source_config.suffix.lower()
    if suffix not in {".xmlcon", ".con"}:
        raise ValueError(f"Not a valid SeaBird configuration file suffix: {source_config}")

    target_raw.parent.mkdir(parents=True, exist_ok=True)

    # Preferred config passed to DatCnv. Keep the original suffix.
    alias_config = target_raw.with_suffix(suffix)
    shutil.copy2(source_config, alias_config)
    validate_or_raise_config(alias_config, context=f"after copying alias {alias_config.name}")

    # Also create common extension variants. The content is identical; this handles
    # PSA files that internally ask for .xmlcon, .XMLCON, .con or .CON.
    alias_names = [
        target_raw.with_suffix(".xmlcon"),
        target_raw.with_suffix(".XMLCON"),
        target_raw.with_suffix(".con"),
        target_raw.with_suffix(".CON"),
        target_raw.parent / source_config.name,
    ]

    for alias in alias_names:
        if alias.name.lower() == alias_config.name.lower():
            continue
        shutil.copy2(source_config, alias)

    return alias_config

def choose_config_for_raw(raw_file: Path, config_files: List[Path]) -> Optional[Path]:
    """
    Choose the configuration file for one raw file.

    In the fixed XMLCON workflow, USER_SUPPLIED_XMLCON takes priority for every cast.
    That prevents accidental use of S1_18_04_26.XML, S2_18_04_26.XML or other sidecar XML files.
    """
    found = auto_find_xmlcon(user_path=None, hex_path=raw_file)
    if found is not None:
        return found

    if not config_files:
        return None

    raw_stem = raw_file.stem.lower()

    def priority(path: Path) -> tuple:
        suffix_score = 0 if path.suffix.lower() == ".xmlcon" else 1
        same_folder_score = 0 if path.parent == raw_file.parent else 1
        same_stem_score = 0 if path.stem.lower() == raw_stem else 1
        loose_stem_score = 0 if (raw_stem in path.stem.lower() or path.stem.lower() in raw_stem) else 1
        return (same_folder_score, same_stem_score, loose_stem_score, suffix_score, len(str(path)))

    valid = [c for c in config_files if c.exists() and c.suffix.lower() in {".xmlcon", ".con"}]
    if not valid:
        return None

    return validate_or_raise_config(sorted(valid, key=priority)[0], context=f"fallback match for {raw_file.name}")


def borrow_missing_xmlcon_files(raw_root: Path) -> pd.DataFrame:
    """
    Copy a sister cast's .xmlcon next to each .hex that has no neighbouring .xmlcon or .con.

    This refuses to act if existing .xmlcon files have different SHA-256 hashes.
    That prevents silently using the wrong calibration if the sensor package changed mid-cruise.
    """
    xmlcon_files = sorted(set(raw_root.rglob("*.xmlcon")) | set(raw_root.rglob("*.XMLCON")))

    if not xmlcon_files:
        raise FileNotFoundError(
            f"No .xmlcon files exist anywhere under:\n  {raw_root}\n\n"
            "Cannot borrow without at least one source config. Recreate an .xmlcon first."
        )

    hashes: Dict[str, List[Path]] = {}
    for p in xmlcon_files:
        h = hashlib.sha256(p.read_bytes()).hexdigest()[:16]
        hashes.setdefault(h, []).append(p)

    if len(hashes) != 1:
        msg_lines = [
            f"Found {len(hashes)} distinct .xmlcon contents under {raw_root}.",
            "Refusing to auto-borrow because the sensor package may have changed.",
            "Inspect manually:",
        ]
        for h, paths in hashes.items():
            msg_lines.append(f"  hash {h}: {len(paths)} file(s)")
            for p in paths[:5]:
                msg_lines.append(f"    {p}")
        raise ValueError("\n".join(msg_lines))

    source = xmlcon_files[0]
    hex_files = sorted(set(raw_root.rglob("*.hex")) | set(raw_root.rglob("*.HEX")))

    records = []
    for hex_path in hex_files:
        sibling_candidates = [
            hex_path.with_suffix(".xmlcon"),
            hex_path.with_suffix(".XMLCON"),
            hex_path.with_suffix(".con"),
            hex_path.with_suffix(".CON"),
        ]
        existing = next((s for s in sibling_candidates if s.exists()), None)

        if existing is not None:
            records.append({
                "hex_file": str(hex_path),
                "action": "skipped_already_has_config",
                "target": str(existing),
                "source": "",
            })
            continue

        target = hex_path.with_suffix(".xmlcon")
        shutil.copy2(source, target)
        records.append({
            "hex_file": str(hex_path),
            "action": "borrowed_xmlcon",
            "target": str(target),
            "source": str(source),
        })

    log = pd.DataFrame(records)
    log.to_csv(OUTPUT_ROOT / "01_xmlcon_borrow_log.csv", index=False, encoding="utf-8-sig")
    return log


def normalise_config_name_for_sbe(config_file: Path) -> str:
    """Return a SeaBird-friendly configuration filename."""
    suffix = config_file.suffix.lower()
    if suffix == ".xml":
        raise ValueError(
            f"Refusing to use a .xml file as a configuration:\n  {config_file}\n\n"
            "Use a real .xmlcon or .con file instead."
        )
    return config_file.name


# Sea-Bird command-line module processes that this pipeline launches. A leftover one (from an
# interrupted run, or a module left sitting on a dialog) keeps the input .hex / output .cnv open and
# blocks the work-folder cleanup, which is what forces the _sbe_work_<timestamp> fallback.
SBE_MODULE_EXES = (
    "DatCnvW.exe", "FilterW.exe", "AlignCTDW.exe", "CellTMW.exe", "LoopEditW.exe",
    "DeriveW.exe", "BinAvgW.exe", "BottleSumW.exe", "WildEditW.exe", "SectionW.exe",
)


def _force_remove_ro(func, path, _exc):
    """shutil.rmtree error handler: clear the read-only bit (WinError 5) then retry the op."""
    try:
        os.chmod(path, stat.S_IWRITE)
    except Exception:
        pass
    func(path)


def _kill_stale_sbe_modules() -> List[str]:
    """Windows only: force-terminate any lingering SBE *W.exe module processes (leftovers from an
    interrupted or dialog-stuck earlier run) that would hold the work folder open. Returns the exe
    names actually terminated. No-op (empty list) on non-Windows."""
    if os.name != "nt":
        return []
    killed = []
    for exe in SBE_MODULE_EXES:
        try:
            r = subprocess.run(["taskkill", "/IM", exe, "/F"], capture_output=True, text=True)
            if r.returncode == 0:            # 0 = at least one instance killed; 128 = none running
                killed.append(exe)
        except Exception:
            pass
    return killed


def _sweep_old_work_folders(keep: Path) -> None:
    """Best-effort delete of leftover _sbe_work_<timestamp> folders (siblings of `keep`, except `keep`
    itself), so they do not accumulate. Any still-locked folder is skipped without erroring."""
    try:
        for p in keep.parent.glob("_sbe_work_*"):          # timestamped fallbacks only; not _sbe_work itself
            try:
                if not p.is_dir() or p.resolve() == keep.resolve():
                    continue
                try:
                    shutil.rmtree(p, onexc=_force_remove_ro)     # Python 3.12+
                except TypeError:
                    shutil.rmtree(p, onerror=_force_remove_ro)   # older Python
            except Exception:
                pass
    except Exception:
        pass


def prepare_no_space_work_folder(inventory: pd.DataFrame, clean_existing_work_folder: bool) -> pd.DataFrame:
    """Copy PSA and raw files to C:\\sbe_work, while preserving the selected command XMLCON."""
    global SBE_WORK_ROOT, SBE_WORK_PSA_ROOT, SBE_WORK_RAW_ROOT, SBE_WORK_OUTPUT_ROOT
    ensure_no_spaces(SBE_WORK_ROOT, "SBE_WORK_ROOT")

    if clean_existing_work_folder and SBE_WORK_ROOT.exists():
        import time

        def _force_remove(func, path, _exc):
            # Clear the read-only bit (WinError 5 on read-only files) then retry the op.
            try:
                os.chmod(path, stat.S_IWRITE)
            except Exception:
                pass
            func(path)

        def _try_clean(root: Path) -> bool:
            try:
                try:
                    shutil.rmtree(root, onexc=_force_remove)     # Python 3.12+
                except TypeError:
                    shutil.rmtree(root, onerror=_force_remove)   # older Python
            except Exception:
                return False
            return not root.exists()

        cleaned = False
        for _attempt in range(3):
            if _try_clean(SBE_WORK_ROOT):
                cleaned = True
                break
            time.sleep(1.5)   # a transient lock (antivirus scan / handle release) often clears

        if not cleaned and KILL_STALE_SBE_ON_LOCK:
            # The folder is locked by an open handle. The usual culprit is a leftover SBE module from an
            # earlier (often interrupted) run. End those *W.exe processes and retry the clean, so we do
            # NOT have to spawn a fresh _sbe_work_<timestamp> folder this run.
            killed = _kill_stale_sbe_modules()
            if killed:
                print("Ended lingering SBE module(s) holding the work folder:", ", ".join(killed))
            elif os.name == "nt":
                print("No lingering SBE *W.exe processes found; the lock is something else "
                      "(Explorer preview pane on _sbe_work, OneDrive sync, or antivirus).")
            for _attempt in range(2):
                if _try_clean(SBE_WORK_ROOT):
                    cleaned = True
                    break
                time.sleep(1.5)

        if not cleaned:
            # A file is held OPEN by another process - clearing read-only cannot fix that.
            # Almost always a leftover SBE module from an earlier run still running (e.g.
            # DatCnvW.exe sitting on a popup) with the input .hex open. Don't block this
            # run: switch to a fresh working folder and tell the user how to clean up.
            stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            new_root = SBE_WORK_ROOT.parent / f"{SBE_WORK_ROOT.name}_{stamp}"
            print("WARNING: could not clear the working folder:")
            print(f"           {SBE_WORK_ROOT}")
            print("         A file there is locked by another process (clearing read-only did not help).")
            print("         This is almost always a leftover Sea-Bird module from an earlier run that is")
            print("         still open (e.g. DatCnvW.exe waiting on a dialog). Open Task Manager -> Details,")
            print("         End any SBE *W.exe processes (DatCnvW, FilterW, AlignCTDW, CellTMW, LoopEditW,")
            print("         DeriveW, BinAvgW, BottleSumW) and close the SBE Data Processing GUI, then delete")
            print("         the folder above to reclaim space.")
            print(f"         For now, using a fresh working folder so this run can proceed:")
            print(f"           {new_root}")
            SBE_WORK_ROOT = new_root
            SBE_WORK_PSA_ROOT = SBE_WORK_ROOT / "sbe_psa"
            SBE_WORK_RAW_ROOT = SBE_WORK_ROOT / "raw"
            SBE_WORK_OUTPUT_ROOT = SBE_WORK_ROOT / "sbe_outputs"

    if SWEEP_OLD_WORK_FOLDERS:
        _sweep_old_work_folders(keep=SBE_WORK_ROOT)   # remove stray _sbe_work_<timestamp> folders

    ensure_folder(SBE_WORK_ROOT)
    ensure_folder(SBE_WORK_PSA_ROOT)
    ensure_folder(SBE_WORK_RAW_ROOT)
    ensure_folder(SBE_WORK_OUTPUT_ROOT)

    # Copy selected PSA files into the work folder using canonical names.
    psa_copy_records = []
    for module in expected_enabled_modules():
        if module.get("processor"):
            continue  # non-SBE Python step: nothing to copy
        source_psa = resolve_psa_for_module(module)

        canonical_name = (
            module.get("psa_canonical")
            or module.get("psa")
            or module.get("psa_file")
        )

        if canonical_name is None:
            raise KeyError(
                "Could not determine the PSA filename for this module. "
                f"Module record was: {module}"
            )

        canonical_name = Path(canonical_name).name

        target_psa = SBE_WORK_PSA_ROOT / canonical_name
        if source_psa.stat().st_size == 0:
            raise IOError(
                f"Source PSA is zero bytes (likely a OneDrive Files-On-Demand "
                f"placeholder):\n{source_psa}\n\n"
                "Right-click the parent folder in Explorer and choose "
                "'Always keep on this device', then rerun."
            )
        shutil.copy2(source_psa, target_psa)
        psa_copy_records.append({
            "module": module["name"],
            "source_psa": str(source_psa),
            "work_psa": str(target_psa),
        })

    # Bottle mode uses the bottle DatCnv PSA, but casts WITHOUT an .afm must fall back to a profile
    # DatCnv PSA (bottle-mode DatCnv HANGS on a cast with no .afm). Always build a profile 01_datcnv.psa
    # in the work folder from whatever DatCnv PSA is available (CreateFile=0, so it never needs an .afm),
    # so the fallback cannot silently be missing, which is what makes a no-afm cast hang in bottle mode.
    if APPLY_BOTTLES:
        _prof_src = ensure_profile_datcnv_psa_in_work()
        print(f"Staged no-afm profile DatCnv fallback (01_datcnv.psa, CreateFile=0) from {_prof_src}")
        psa_copy_records.append({
            "module": "01_datcnv (profile fallback for no-afm casts)",
            "source_psa": str(PSA_ROOT / _prof_src),
            "work_psa": str(SBE_WORK_PSA_ROOT / "01_datcnv.psa"),
        })

    # Shallow-cast Loop Edit: stage the fixed-minimum-velocity PSA (06b) alongside the default, so a
    # shallow cast can use it per-cast in the run loop (only primary PSAs are copied above).
    shallow_le = PSA_ROOT / SHALLOW_LOOPEDIT_PSA
    if shallow_le.exists() and shallow_le.stat().st_size > 0:
        shutil.copy2(shallow_le, SBE_WORK_PSA_ROOT / SHALLOW_LOOPEDIT_PSA)
        psa_copy_records.append({
            "module": "06_loopedit (fixed-min-velocity for shallow casts)",
            "source_psa": str(shallow_le),
            "work_psa": str(SBE_WORK_PSA_ROOT / SHALLOW_LOOPEDIT_PSA),
        })
    else:
        print(f"NOTE: shallow Loop Edit PSA not found ({shallow_le}); shallow casts will use the "
              f"default Loop Edit until it is added to psa/.")

    pd.DataFrame(psa_copy_records).to_csv(
        OUTPUT_ROOT / "01_psa_copy_log.csv",
        index=False,
        encoding="utf-8-sig",
    )

    # Blank the File Setup fields (input and output folders, output file, name append) in the WORKING copies.
    # The command line supplies /i, /o and /f, but a name append saved in the GUI is still added to every output
    # name (P45_08: "_test" gave <cast>_test.ros, which Bottle Summary never found). The PSAs in psa/ are untouched.
    from suncat.sbe.psa_fields import blank_output_fields
    sanitize_records = []
    for work_psa in sorted(SBE_WORK_PSA_ROOT.glob("*.psa")):
        text = work_psa.read_bytes().decode("latin-1")   # latin-1 round-trips every byte unchanged
        new_text, removed = blank_output_fields(text)
        if removed:
            work_psa.write_bytes(new_text.encode("latin-1"))
        sanitize_records.append({"work_psa": work_psa.name,
                                 **{f"blanked_{k}": v for k, v in removed.items()}})
        if "NameAppend" in removed:
            print(f"NOTE: {work_psa.name} had name append {removed['NameAppend']!r}; blanked in the working copy "
                  f"(psa/ is unchanged, re-save it in the Sea-Bird GUI to clear it there).")
    pd.DataFrame(sanitize_records).to_csv(
        OUTPUT_ROOT / "01_psa_sanitize_log.csv",
        index=False,
        encoding="utf-8-sig",
    )

    records = []
    for _, row in inventory.iterrows():
        cast_id = safe_name(row["cast_id"])
        source_raw = Path(row["raw_file"])
        source_config = Path(row["config_file"])

        if not source_raw.exists():
            raise FileNotFoundError(f"Raw file does not exist:\n{source_raw}")
        if not source_config.exists():
            raise FileNotFoundError(f"Configuration file does not exist:\n{source_config}")

        source_config = validate_or_raise_config(source_config.resolve(), context=f"selected config for {cast_id}")

        cast_work_raw_dir = ensure_folder(SBE_WORK_RAW_ROOT / cast_id)
        target_raw = cast_work_raw_dir / source_raw.name
        if source_raw.stat().st_size == 0:
            raise IOError(
                f"Source raw file is zero bytes (likely a OneDrive "
                f"Files-On-Demand placeholder):\n{source_raw}\n\n"
                "Right-click the parent folder in Explorer and choose "
                "'Always keep on this device', then rerun."
            )
        shutil.copy2(source_raw, target_raw)
        try:
            os.chmod(target_raw, stat.S_IWRITE)   # keep staged copy writable (read-only .hex would block later cleanup)
        except Exception:
            pass

        # Bottle mode: stage the .afm beside the .hex with the SAME basename so DatCnv
        # (Auto-Fire Module source) finds it automatically. Missing .afm is not fatal;
        # that cast just gets no bottle file.
        work_afm_file = ""
        afm_src = row.get("afm_file", "") if hasattr(row, "get") else ""
        if APPLY_BOTTLES and afm_src:
            afm_src_path = Path(afm_src)
            n_firings = afm_firing_count(afm_src_path) if afm_src_path.exists() else 0
            if afm_src_path.exists() and n_firings == 0:
                from suncat.sbe.afm import describe_unusable
                _why = describe_unusable(afm_src_path) or "no bottle firings (SBE 55 status header only)"
                print(f"NOTE: {afm_src_path.name} holds {_why}; "
                      f"{cast_id} is processed profile-only. If bottles were closed on this cast, their depths "
                      f"must come from the sampling log (build_bottle_table.py).")
            if afm_src_path.exists() and n_firings > 0:
                target_afm = target_raw.with_suffix(afm_src_path.suffix)
                shutil.copy2(afm_src_path, target_afm)
                try:
                    os.chmod(target_afm, stat.S_IWRITE)
                except Exception:
                    pass
                work_afm_file = str(target_afm)

        # We still keep one archive copy of the selected config in C:\\sbe_work, but the command
        # can use the original Calibration folder path when USE_ORIGINAL_USER_XMLCON_FOR_COMMAND is True.
        if CREATE_CAST_CONFIG_ALIAS:
            target_config = create_cast_config_alias(source_config=source_config, target_raw=target_raw)
        else:
            target_config = cast_work_raw_dir / normalise_config_name_for_sbe(source_config)
            shutil.copy2(source_config, target_config)
            validate_or_raise_config(target_config, context=f"working copy for {cast_id}")

        if (
            globals().get("USE_ORIGINAL_USER_XMLCON_FOR_COMMAND", False)
            and globals().get("USER_SUPPLIED_XMLCON", None) is not None
        ):
            command_config = validate_or_raise_config(
                Path(globals()["USER_SUPPLIED_XMLCON"]).resolve(),
                context=f"command config for {cast_id}",
            )
        else:
            command_config = target_config

        records.append({
            "cast_id": cast_id,
            "source_raw_file": str(source_raw),
            "source_config_file": str(source_config),
            "work_raw_file": str(target_raw),
            "work_config_file": str(target_config),
            "command_config_file": str(command_config),
            "work_afm_file": work_afm_file,
            "config_alias_created": CREATE_CAST_CONFIG_ALIAS,
            "uses_original_user_xmlcon_for_command": bool(
                globals().get("USE_ORIGINAL_USER_XMLCON_FOR_COMMAND", False)
                and globals().get("USER_SUPPLIED_XMLCON", None) is not None
            ),
        })

    work_inventory = pd.DataFrame(records)
    work_inventory.to_csv(
        OUTPUT_ROOT / "01_working_copy_inventory.csv",
        index=False,
        encoding="utf-8-sig",
    )
    return work_inventory


def find_work_psa(module: Dict[str, Any]) -> Path:
    """Find the canonical copied PSA file in the no-space working folder.

    Tolerant of un-normalised module dicts: tries 'psa_canonical' first,
    then falls back to 'psa' or 'psa_file' (using only the basename), so
    we don't crash with KeyError if Section 2B was skipped.
    """
    canonical = (
        module.get("psa_canonical")
        or (Path(module["psa"]).name if module.get("psa") else None)
        or (Path(module["psa_file"]).name if module.get("psa_file") else None)
    )
    if canonical is None:
        raise KeyError(
            "Module record has no PSA filename. Expected one of "
            "'psa_canonical', 'psa', or 'psa_file'. "
            f"Got keys: {sorted(module.keys())}"
        )
    psa_path = SBE_WORK_PSA_ROOT / canonical
    if not psa_path.exists():
        raise FileNotFoundError(
            f"Copied PSA file does not exist:\n{psa_path}\n\n"
            "Run Section 5D again."
        )
    return psa_path


def build_sbe_command(
    exe_path: Path,
    input_file: Path,
    output_dir: Path,
    output_file: str,
    psa_file: Path,
    config_file: Optional[Path] = None,
    extra_args: Optional[List[str]] = None,
) -> List[str]:
    """Build a Sea-Bird command line call using no-space arguments.

    Thin wrapper: creates the output folder, rejects paths with spaces, and computes the local-name
    flag from this script's globals, then delegates the pure argument assembly to suncat.sbe.command.
    """
    from suncat.sbe.command import build_command
    ensure_folder(output_dir)
    for label, p in [
        ("input_file", input_file),
        ("output_dir", output_dir),
        ("psa_file", psa_file),
        ("config_file", config_file),
    ]:
        if p is None:
            continue
        ensure_no_spaces(p, label)
    use_local = bool(globals().get("RUN_FROM_INPUT_FILE_FOLDER", False)) and bool(
        globals().get("USE_LOCAL_INPUT_AND_CONFIG_NAMES", True)
    )
    return build_command(
        exe_path, input_file, output_dir, output_file, psa_file,
        config_file=config_file, extra_args=extra_args, use_local_names=use_local,
    )


def command_to_text(command: List[str]) -> str:
    """Convert command list to readable Windows command text."""
    from suncat.sbe.command import command_to_text as _ctt
    return _ctt(command)


def run_command(
    command: List[str],
    log_path: Path,
    working_dir: Optional[Path] = None,
    timeout_seconds: Optional[int] = None,
) -> Tuple[int, str, str]:
    """Run one SeaBird command and save stdout and stderr."""
    ensure_folder(log_path.parent)
    started = datetime.now().isoformat(timespec="seconds")

    try:
        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            shell=False,
            cwd=str(working_dir) if working_dir else None,
            timeout=timeout_seconds,
        )
        return_code = result.returncode
        stdout_text = result.stdout or ""
        stderr_text = result.stderr or ""
    except subprocess.TimeoutExpired as exc:
        return_code = 124
        stdout_text = exc.stdout or ""
        stderr_text = (exc.stderr or "") + "\nCommand timed out."
    except Exception as exc:
        return_code = 1
        stdout_text = ""
        stderr_text = repr(exc)

    finished = datetime.now().isoformat(timespec="seconds")
    log_text = [
        f"Started: {started}",
        f"Finished: {finished}",
        f"Return code: {return_code}",
        f"Working directory: {working_dir if working_dir else ''}",
        "",
        "Command:",
        command_to_text(command),
        "",
        "STDOUT:",
        stdout_text or "(empty)",
        "",
        "STDERR:",
        stderr_text or "(empty)",
        "",
    ]
    log_path.write_text("\n".join(log_text), encoding="utf-8")
    return return_code, stdout_text, stderr_text


def find_expected_output(
    output_dir: Path,
    output_file: str,
    started_at: Optional[datetime] = None,
) -> Optional[Path]:
    """Locate a module output, tolerant of PSA-driven renaming.

    First tries the exact expected filename. If that is missing but the
    module exited cleanly, scan the output directory for files with the same
    extension written since `started_at`. This catches common SBE cases where
    a PSA append flag or output template changes the final filename.
    """
    expected = output_dir / output_file
    if expected.exists():
        return expected
    if not output_dir.exists():
        return None

    suffix = Path(output_file).suffix.lower()
    if suffix:
        patterns = [f"*{suffix}"]
        if suffix == ".asc":
            patterns.extend(["*.txt", "*.csv"])
    else:
        patterns = ["*"]

    candidates: List[Path] = []
    for pattern in patterns:
        candidates.extend(output_dir.glob(pattern))

    # Remove folders and duplicate paths.
    unique_candidates = []
    seen = set()
    for candidate in candidates:
        key = str(candidate).lower()
        if candidate.is_file() and key not in seen:
            unique_candidates.append(candidate)
            seen.add(key)
    candidates = unique_candidates

    if started_at is not None:
        cutoff = started_at.timestamp() - 2  # 2 second grace for clock skew
        candidates = [p for p in candidates if p.stat().st_mtime >= cutoff]
    if not candidates:
        return None
    candidates.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    return candidates[0]



def copy_with_log(source: Path, destination: Path, records: List[Dict[str, Any]], cast_id: str, product_type: str) -> None:
    """Copy one product and append an audit record."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    status = "planned_not_run"
    message = ""

    if RUN_SBE_COMMANDS:
        if source.exists():
            shutil.copy2(source, destination)
            status = "copied"
        else:
            status = "source_missing"
            message = f"Source file does not exist: {source}"

    records.append({
        "cast_id": cast_id,
        "product_type": product_type,
        "source_path": str(source),
        "destination_path": str(destination),
        "run_requested": RUN_SBE_COMMANDS,
        "status": status,
        "message": message,
    })


def df_to_markdown_safe(df: pd.DataFrame) -> str:
    """Create a markdown table without requiring tabulate."""
    try:
        return df.to_markdown(index=False)
    except Exception:
        return "```text\n" + df.to_csv(index=False) + "\n```"


def write_validation_report(output_root: Path, module_df: pd.DataFrame) -> None:
    """Write validation results to CSV files for audit."""
    ensure_folder(output_root)
    module_df.to_csv(output_root / "00_preflight_module_check.csv", index=False, encoding="utf-8-sig")


def write_markdown_readme(output_root: Path, module_validation_df: Optional[pd.DataFrame] = None) -> None:
    """Write a README for the processing run."""
    ensure_folder(output_root)
    module_table = df_to_markdown_safe(pd.DataFrame(MODULE_SEQUENCE))
    validation_table = df_to_markdown_safe(module_validation_df) if module_validation_df is not None else "Validation table was not supplied."

    text = f"""# Step 1 SBE terminal processing

Generated on: {datetime.now().isoformat(timespec="seconds")}

## Purpose

This folder contains the internal audit trail for official Sea-Bird SBE Data Processing runs controlled from Python.

Python is used to copy files, build commands, run official Sea-Bird modules, record logs and save summaries.

## Processing design

The script runs the Amala-approved linear CTD sequence first:

```text
DatCnv > Filter > AlignCTD > CellTM > Section(python) > LoopEdit > Derive
```

Filter (P 1.0 s, T + C 0.5 s) runs before Align; CellTM runs after Align; Section is a
non-SBE Python step that removes the leading surface soak + equilibration dip (keeping
downcast + upcast) so LoopEdit's running-max pressure rule is not poisoned by the dip.

After Derive, the workflow branches into two Bin Average products from the same unbinned
derived CNV:

```text
1 m downcast only  (science profiles)
1 s full cast      (for SUNA matching)
```

## Why a no-space working folder is used

The Sea-Bird command line modules can fail when input, output, configuration or PSA paths contain spaces.

This version copies working inputs to:

```text
{SBE_WORK_ROOT}
```

## Active raw input folder

```text
{RAW_INPUT_ROOT}
```

## PSA setup folder

```text
{PSA_ROOT}
```

## SBE executable folder

```text
{SBE_BIN_DIR}
```

## Internal output audit folder

```text
{OUTPUT_ROOT}
```

## L1 CTD deliverable folder

```text
{L1_CTD_ROOT}
```

## Module sequence and branches

{module_table}

## Module validation

{validation_table}
"""
    (output_root / "README_sbe_terminal_processing.md").write_text(text, encoding="utf-8")


# ==========================================================================
# 3B. Python Section step (non-SBE): remove leading soak + equilibration dip
# ==========================================================================
#
# Sea-Bird's own Section module cuts on fixed scan or pressure ranges and cannot
# auto-detect our staged equilibration dip. This step reproduces the motion-based
# descent-onset logic validated in step00b/step00c: it keeps everything from the
# start of the single continuous descent onward (downcast + upcast), removing only
# the leading surface soak and equilibration dip. Downcast selection is left to
# Bin Average. Data rows are preserved BYTE-FOR-BYTE (only a contiguous tail is
# kept), so the file stays a valid SBE .cnv for LoopEdit and Derive; only the
# header's "# nvalues" count is updated to match.

SECTION_SOAK_MIN_DROP_DB = 0.10   # (old rule) min pressure increase over ~1 s to count as descending
# SBE writes fixed-width fields; a value that fills its width touches its neighbour ('3.5623-70560.0000', the
# unused flECO-AFL1 channel), so data rows are split on numbers, not on whitespace
_CNV_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
SECTION_DEFAULT_FS = 24.0         # fallback sample rate if the header has no interval


def _cnv_pressure_column(header_lines: List[str]) -> Optional[int]:
    """Return the 0-based data-column index of pressure from '# name N = prDM: ...'."""
    name_re = re.compile(r"#\s*name\s+(\d+)\s*=\s*([^:]+?)\s*[:=]", re.I)
    press_tokens = ("prdm", "prdm", "prm", "pr ", "prsm", "pressure")
    best = None
    for line in header_lines:
        m = name_re.search(line)
        if not m:
            continue
        idx = int(m.group(1))
        label = m.group(2).strip().lower()
        # strong match on the usual strain-gauge pressure names
        if label in ("prdm", "prm", "prsm") or label.startswith("prdm"):
            return idx
        if best is None and "pr" in label and "spar" not in label:
            best = idx
    return best


def _cnv_sample_rate(header_lines: List[str]) -> float:
    """Read the sample rate (Hz) from '# interval = seconds: X'; fallback to default."""
    for line in header_lines:
        low = line.lower()
        if "interval" in low and "seconds" in low:
            m = re.search(r"seconds\s*:\s*([0-9.eE+-]+)", line)
            if m:
                try:
                    dt = float(m.group(1))
                    if dt > 0:
                        return 1.0 / dt
                except ValueError:
                    pass
    return SECTION_DEFAULT_FS


def _descent_onset(pressure, fs: float) -> int:
    """First scan of the final descent from near the surface (suncat.section.final_descent_start).

    Until Dec 2026 this walked back from the deepest scan while the package kept descending, and fell back to the
    8 dbar crossing when that was too short. A pause mid-descent started the section there (P45_07 cast 06 at
    114.7 of 130.5 dbar, P45_08 cast 01 at 72.8 of 88.7) and a stall at the bottom sent it to 8 dbar (9 of
    P45_06's 11 casts). The old rule is suncat.section.legacy_descent_onset; tools/section_onset_dryrun.py prints
    both for every cast."""
    return final_descent_start(pressure, fs)[0]


def _cast_max_pressure(cnv_path) -> Optional[float]:
    """Max pressure (dbar) in a .cnv, or None if unreadable. Gates the shallow-cast handling."""
    try:
        lines = Path(cnv_path).read_bytes().splitlines(keepends=True)
    except Exception:
        return None
    end = next((i for i, l in enumerate(lines) if l.strip().upper().startswith(b"*END*")), None)
    if end is None:
        return None
    header = [l.decode("latin-1", "replace").rstrip("\r\n") for l in lines[:end + 1]]
    pcol = _cnv_pressure_column(header)
    if pcol is None:
        return None
    mx = None
    for l in lines[end + 1:]:
        parts = l.decode("latin-1", "replace").split()
        if pcol < len(parts):
            try:
                v = float(parts[pcol])
            except ValueError:
                continue
            if mx is None or v > mx:
                mx = v
    return mx


def section_cnv(input_cnv: Path, output_cnv: Path) -> Dict[str, Any]:
    """Write a sectioned copy of an SBE .cnv: keep [descent onset : end], drop the
    leading soak + dip. Header preserved verbatim except '# nvalues'. Returns info."""
    input_cnv = Path(input_cnv)
    output_cnv = Path(output_cnv)
    output_cnv.parent.mkdir(parents=True, exist_ok=True)

    # Read as BYTES and keep original line endings. SBE .cnv files are CRLF and
    # SBE's header parser only recognises CRLF; reading/writing in text mode would
    # collapse \r\n to \n and make SBE see the whole header as one over-long line
    # ("Header line length exceeds buffer length"). Binary preserves CRLF exactly.
    raw = input_cnv.read_bytes()
    lines = raw.splitlines(keepends=True)   # bytes lines, terminators preserved

    end_idx = None
    for i, line in enumerate(lines):
        if line.strip().upper().startswith(b"*END*"):
            end_idx = i
            break
    if end_idx is None:
        raise ValueError(f"No *END* marker found in {input_cnv.name}; not a readable .cnv")

    header = lines[:end_idx + 1]
    data = lines[end_idx + 1:]
    data_rows = [ln for ln in data if ln.strip() != b""]   # exact bytes, non-empty rows
    n_in = len(data_rows)
    if n_in == 0:
        raise ValueError(f"{input_cnv.name} has no data rows after *END*")

    header_text = [ln.decode("latin-1", "replace").rstrip("\r\n") for ln in header]
    pcol = _cnv_pressure_column(header_text)
    if pcol is None:
        raise ValueError(f"Could not find a pressure column in {input_cnv.name} header")
    fs = _cnv_sample_rate(header_text)

    # parse pressure per row (decode a copy for parsing; write the raw bytes untouched)
    import numpy as np
    pressure = np.full(n_in, np.nan)
    for k, ln in enumerate(data_rows):
        parts = _CNV_NUM.findall(ln.decode("latin-1", "replace"))   # not .split(): see _CNV_NUM
        if pcol < len(parts):
            try:
                pressure[k] = float(parts[pcol])
            except ValueError:
                pressure[k] = np.nan

    start, _onset = final_descent_start(pressure, fs)
    # Shallow-cast floor (Leah, Oct 2026), revised Dec 2026. It took the FIRST crossing of SECTION_SHALLOW_FLOOR_DB
    # in the record and started there whenever that came earlier: on a cast with a soak that crossing is on the
    # way DOWN TO the soak, so the section held the soak, the return to the surface and only then the descent
    # (P45_07 casts 24 to 26: Loop Edit flagged 75 to 84% of their "down-cast" scans, and their 5 to 11 m bins
    # came from the unpumped first descent). The start above already begins at the near-surface turn, so the
    # floor now only REPORTS a shallow cast whose start is deeper than it; it never moves the start before the soak.
    _p_max = float(np.nanmax(pressure)) if np.isfinite(pressure).any() else 0.0
    _floor_note = ""
    if _p_max < SHALLOW_CAST_MAX_DB and pressure[start] > SECTION_SHALLOW_FLOOR_DB:
        _floor_note = (f"shallow cast starts at {pressure[start]:.1f} dbar, below the {SECTION_SHALLOW_FLOOR_DB:g} dbar "
                       "floor: the package did not come back near the surface after the soak; check the cast")
        print(f"   Section NOTE {input_cnv.name}: {_floor_note}")
    kept = data_rows[start:]
    n_out = len(kept)

    # update the '# nvalues = N' line in the header bytes (leave every other byte intact)
    nval_re = re.compile(rb"(#\s*nvalues\s*=\s*)(\d+)", re.I)
    new_header = []
    for ln in header:
        if nval_re.search(ln):
            ln = nval_re.sub(lambda mm: mm.group(1) + str(n_out).encode("ascii"), ln)
        new_header.append(ln)

    with open(output_cnv, "wb") as fh:   # binary write preserves CRLF
        fh.writelines(new_header)
        fh.writelines(kept)

    return {
        "pressure_col": pcol,
        "sample_rate_hz": round(fs, 4),
        "rows_in": n_in,
        "rows_kept": n_out,
        "rows_removed_soak_dip": n_in - n_out,
        "onset_scan": start,
        "p_at_onset_db": round(float(pressure[start]), 2) if n_out else "",
        "p_max_db": round(float(np.nanmax(pressure)), 2),
        "shallow_cast": bool(np.isfinite(pressure).any() and float(np.nanmax(pressure)) < SHALLOW_CAST_MAX_DB),
        "shallow_floor_db": SECTION_SHALLOW_FLOOR_DB,
        "onset_rule": "final descent from near the surface (suncat.section.final_descent_start)",
        "onset_stop": _onset["stop"],
        "soak_db": round(_onset["soak_db"], 2) if np.isfinite(_onset["soak_db"]) else "",
        "shallow_floor_note": _floor_note,
        "largest_rise_in_descent_db": round(_onset["largest_rise_db"], 2) if np.isfinite(_onset["largest_rise_db"]) else "",
    }


# DatCnv "Create file types" (CreateFile) enum, confirmed by elimination from a failed
# P45_07_CTD_02 run (return 0 but no .cnv when CreateFile=1):
#   0 = Create converted data (.cnv) file        -> writes .cnv only  (profile default)
#   1 = Create bottle (.ros) file                -> writes .ros only  (NO .cnv)  <-- earlier bug
#   2 = Create both data and bottle (.ros) file  -> writes .cnv AND .ros          <-- what we want
DATCNV_CREATEFILE_BOTH = "2"
DATCNV_SCANRANGE_AFM = "0"   # Source of scan range data = Auto-Fire Module or ECO (.afm)


def ensure_bottle_datcnv_psa() -> Optional[Path]:
    """When APPLY_BOTTLES, make sure psa/01_datcnv_bottles.psa exists AND is correct.

    Derived from psa/01_datcnv.psa by setting:
      CreateFile      -> 2  (Create both data and bottle file)  [was wrongly 1 = bottle only]
      ScanRangeSource -> 0  (Source of scan range data = Auto-Fire Module .afm)
    Everything else (output variables, Tau/hysteresis, scan-range offset/duration) is
    inherited from the profile PSA. It also SELF-HEALS: if an existing bottle PSA does not
    already have CreateFile=2, it is regenerated (fixes the earlier bottle-only file)."""
    if not APPLY_BOTTLES:
        return None
    target = PSA_ROOT / "01_datcnv_bottles.psa"
    correct = f'<CreateFile value="{DATCNV_CREATEFILE_BOTH}"'
    if target.exists():
        existing = target.read_text(encoding="utf-8", errors="replace")
        if correct in existing and f'<ScanRangeSource value="{DATCNV_SCANRANGE_AFM}"' in existing:
            return target
        print(f"Fixing stale bottle DatCnv PSA (CreateFile was not {DATCNV_CREATEFILE_BOTH}=both): {target}")

    source = PSA_ROOT / "01_datcnv.psa"
    if not source.exists():
        raise FileNotFoundError(
            f"Cannot derive the bottle DatCnv PSA: {source} does not exist.\n"
            "Build 01_datcnv.psa first (profile PSA), or add 01_datcnv_bottles.psa yourself."
        )
    text = source.read_text(encoding="utf-8", errors="replace")
    patched = re.sub(r'(<CreateFile\s+value=")\d+(")', r'\g<1>' + DATCNV_CREATEFILE_BOTH + r'\g<2>', text)
    patched = re.sub(r'(<ScanRangeSource\s+value=")\d+(")', r'\g<1>' + DATCNV_SCANRANGE_AFM + r'\g<2>', patched)
    if (f'<CreateFile value="{DATCNV_CREATEFILE_BOTH}"' not in patched
            or f'<ScanRangeSource value="{DATCNV_SCANRANGE_AFM}"' not in patched):
        raise ValueError(
            "Could not patch CreateFile/ScanRangeSource in 01_datcnv.psa.\n"
            "Build 01_datcnv_bottles.psa in the DatCnv GUI (Create both data and bottle file; "
            "Source of scan range data = Auto-Fire Module or ECO (.AFM) file) and drop it in psa/."
        )
    target.write_text(patched, encoding="utf-8")
    print(f"Wrote bottle DatCnv PSA (Create both + AFM, CreateFile={DATCNV_CREATEFILE_BOTH}): {target}")
    return target


def ensure_profile_datcnv_psa_in_work() -> str:
    """Guarantee a profile (.cnv-only) DatCnv PSA exists in the work folder as 01_datcnv.psa, so a cast
    WITHOUT an .afm falls back cleanly. Bottle-mode DatCnv (Source of scan range = AFM) HANGS on a cast
    that has no .afm, so a dependable profile fallback is essential. It is built with CreateFile=0 (data
    file only, no .ros, so no .afm is ever read) from, in priority order: psa/01_datcnv_bottles.psa (so the
    profile-only casts get exactly the bottle casts' variables and oxygen settings), psa/01_datcnv.psa, or the
    newest psa/01_datcnv.psa.bak*. Returns the source filename. Raises if none is present.

    P45_08 showed why the bottle PSA comes first: the June 2026 .bak used before converted oxygen with tau
    correction ON, the bottle PSA (and docs/PROCESSING_PARAMETERS.md) with it OFF, so casts 06, 09 and 10 had
    differently corrected sbeox0Mm/L from the other six."""
    sources = [PSA_ROOT / "01_datcnv_bottles.psa", PSA_ROOT / "01_datcnv.psa"]
    sources += sorted(PSA_ROOT.glob("01_datcnv.psa.bak*"), key=lambda p: p.stat().st_mtime, reverse=True)
    src = next((p for p in sources if p.exists() and p.stat().st_size > 0), None)
    if src is None:
        raise FileNotFoundError(
            "APPLY_BOTTLES is on but there is no DatCnv PSA to build the no-afm profile fallback from.\n"
            f"Add 01_datcnv.psa (or a 01_datcnv.psa.bak*, or 01_datcnv_bottles.psa) to {PSA_ROOT}.")
    text = src.read_text(encoding="utf-8", errors="replace")
    patched = re.sub(r'(<CreateFile\s+value=")\d+(")', r'\g<1>0\g<2>', text)   # .cnv only => no .afm needed
    patched = re.sub(r'(<ScanRangeSource\s+value=")\d+(")', r'\g<1>3\g<2>', patched)   # the profile default
    if '<CreateFile value="0"' not in patched:
        patched = text                                                         # no CreateFile tag; use as-is
    (SBE_WORK_PSA_ROOT / "01_datcnv.psa").write_text(patched, encoding="utf-8")

    # If the bottle PSA is absent the fallback came from elsewhere; say which settings that changes.
    if src.name != "01_datcnv_bottles.psa":
        print(f"NOTE: profile fallback built from {src.name} (no 01_datcnv_bottles.psa in {PSA_ROOT}).")
    return src.name


def find_afm_for_cast(hex_path: Path) -> Optional[Path]:
    """Return the Auto-Fire Module (.afm) with the SAME basename as the raw .hex, else None.

    Only same-basename matching is used: DatCnv itself pairs <cast>.afm with <cast>.hex,
    and casts usually share one L0 folder, so a 'single .afm in folder' fallback would
    attach the wrong cast's bottle firings."""
    for ext in (".afm", ".AFM"):
        cand = hex_path.with_suffix(ext)
        if cand.exists():
            return cand
    return None


def afm_firing_count(afm_path: Path) -> int:
    """Number of firings in an .afm that DatCnv can place in the cast (suncat.sbe.afm).

    A firing needs scan data: P45_07_CTD_05.afm lists six 'user cmd' records at one second, each with scan field 0
    and blank scan lines, and DatCnv wrote no .ros. An .afm with no records (P45_08_CTD_09, status header only)
    makes bottle-mode DatCnv stop without output. Either way the cast is processed profile-only."""
    from suncat.sbe.afm import usable_firing_count
    return usable_firing_count(afm_path)


# ==========================================================================
# 4. Preflight checks
# ==========================================================================


OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)

try:
    if APPLY_BOTTLES:
        ensure_bottle_datcnv_psa()   # make/confirm 01_datcnv_bottles.psa before validation
    module_validation_df = validate_processing_setup()
    preflight = module_validation_df.copy()
    # Settings the later steps depend on (docs/PROCESSING_PARAMETERS.md): the 1 s Bin Average keeps every second,
    # the 1 m one excludes Loop Edit's flags. A PSA saved otherwise stops the run here (suncat.sbe.psa_settings).
    from suncat.sbe.psa_settings import check as _check_psa_settings
    _psa_problems = _check_psa_settings(PSA_ROOT)
    if _psa_problems:
        raise RuntimeError("PSA settings differ from docs/PROCESSING_PARAMETERS.md:\n  " + "\n  ".join(_psa_problems)
                           + "\nOpen the PSA in SBE Data Processing, set it as documented, Save, and rerun.")

    write_validation_report(
        output_root=OUTPUT_ROOT,
        module_df=module_validation_df,
    )

    write_markdown_readme(
        output_root=OUTPUT_ROOT,
        module_validation_df=module_validation_df,
    )

    print(preflight)

    print("Preflight check passed.")
    print("Original source folders, SeaBird executables and usable PSA files were found.")
    print(f"Preflight files written to: {OUTPUT_ROOT}")

except Exception as error:
    print("Preflight check failed.")
    print("\nProblem:")
    print(error)
    print("\nFix this before setting RUN_SBE_COMMANDS = True.")
    raise


# ==========================================================================
# 5. Find raw files and selected configuration file
# ==========================================================================

raw_files = find_files_by_patterns(
    root=RAW_INPUT_ROOT,
    patterns=RAW_FILE_PATTERNS,
)

if TEST_SINGLE_CAST_ONLY:
    raw_files = [p for p in raw_files if p.stem == TEST_CAST_ID]
    if not raw_files:
        raise FileNotFoundError(
            f"TEST_SINGLE_CAST_ONLY is True, but no raw file named {TEST_CAST_ID}.hex was found under:\n"
            f"{RAW_INPUT_ROOT}\n\n"
            "Either check TEST_CAST_ID or set TEST_SINGLE_CAST_ONLY = False."
        )

if not raw_files:
    raise FileNotFoundError(
        f"No raw files found under:\n{RAW_INPUT_ROOT}\n\n"
        f"Patterns used:\n{RAW_FILE_PATTERNS}"
    )

# A cast saved without its extension (P45_08_CTD_01 on P45_08) is invisible to *.hex; name it rather than skip it.
_found = {p.resolve() for p in raw_files}
for _p in sorted(RAW_INPUT_ROOT.rglob("*")):
    if _p.is_file() and _p.suffix == "" and _p.resolve() not in _found:
        try:
            _head = _p.open("rb").read(1024).decode("latin-1")
        except OSError:
            continue
        if _head.startswith("* Sea-Bird"):
            # The header's own FileName line says what the upload was saved as (.hex data or .afm firings).
            _m = re.search(r"^\*\s*FileName\s*=\s*.*?(\.[A-Za-z]+)\s*$", _head, re.M)
            _ext = _m.group(1).lower() if _m else "?"
            print(f"WARNING: {_p} ({_p.stat().st_size} bytes) is a Sea-Bird file with no extension, so it was NOT "
                  f"processed. Its header names a {_ext} file; rename it to {_p.name}{_ext} and run again.")

sidecar_xml_files = sorted(set(RAW_INPUT_ROOT.rglob("*.XML")) | set(RAW_INPUT_ROOT.rglob("*.xml")))

if USER_SUPPLIED_XMLCON is not None:
    selected_xmlcon = validate_or_raise_config(
        Path(USER_SUPPLIED_XMLCON).expanduser().resolve(),
        context="USER_SUPPLIED_XMLCON from settings cell",
    )
    config_files = [selected_xmlcon]
else:
    config_files = find_files_by_patterns(
        root=RAW_INPUT_ROOT,
        patterns=CONFIG_FILE_PATTERNS,
    )
    if not config_files and not BORROW_MISSING_XMLCON:
        raise FileNotFoundError(
            "No valid .xmlcon or .con configuration files were found and BORROW_MISSING_XMLCON is False."
        )

raw_inventory_preview = pd.DataFrame(
    {
        "raw_file": [str(p) for p in raw_files],
        "cast_id": [p.stem for p in raw_files],
        "size_bytes": [p.stat().st_size for p in raw_files],
    }
)

print(raw_inventory_preview)
print(f"Raw files selected for this run: {len(raw_files)}")
print(f"TEST_SINGLE_CAST_ONLY: {TEST_SINGLE_CAST_ONLY}")
print(f"TEST_CAST_ID: {TEST_CAST_ID}")


# ==========================================================================
# 5A. Configuration inventory
# ==========================================================================


if USER_SUPPLIED_XMLCON is not None:
    print("USER_SUPPLIED_XMLCON is active. Skipping XMLCON borrowing and raw-tree config search.")
    config_files = [
        validate_or_raise_config(
            Path(USER_SUPPLIED_XMLCON).expanduser().resolve(),
            context="USER_SUPPLIED_XMLCON inventory refresh",
        )
    ]
else:
    if BORROW_MISSING_XMLCON:
        print("BORROW_MISSING_XMLCON = True, checking whether safe borrowing is possible...")
        xmlcon_borrow_log = borrow_missing_xmlcon_files(RAW_INPUT_ROOT)
        print(xmlcon_borrow_log)
    else:
        print("BORROW_MISSING_XMLCON = False, no configuration files were copied.")

    config_files = find_files_by_patterns(
        root=RAW_INPUT_ROOT,
        patterns=CONFIG_FILE_PATTERNS,
    )

if not config_files:
    raise FileNotFoundError(
        "No .con or .xmlcon files are available. Set USER_SUPPLIED_XMLCON to the correct SeaBird configuration file."
    )

config_inventory_records = []
for config_file in config_files:
    config_file = validate_or_raise_config(Path(config_file).resolve(), context="config inventory")
    stat = config_file.stat()
    config_inventory_records.append({
        "config_stem": config_file.stem,
        "config_suffix": config_file.suffix.lower(),
        "config_file": str(config_file),
        "config_size_kb": round(stat.st_size / 1024, 2),
        "config_date_modified": datetime.fromtimestamp(stat.st_mtime).isoformat(timespec="seconds"),
        "config_source": "USER_SUPPLIED_XMLCON" if USER_SUPPLIED_XMLCON is not None else "auto_search",
    })

config_inventory = pd.DataFrame(config_inventory_records)
config_inventory.to_csv(OUTPUT_ROOT / "01_config_file_inventory.csv", index=False, encoding="utf-8-sig")

print(config_inventory)
print(f"Configuration files available after inventory step: {len(config_inventory)}")


# ==========================================================================
# 5B. Match raw files to the selected configuration file
# ==========================================================================


inventory_records = []

for raw_file in raw_files:
    config_file = choose_config_for_raw(raw_file=raw_file, config_files=config_files)
    raw_stat = raw_file.stat()

    if config_file is not None:
        config_match_status = "matched"
        config_suffix = config_file.suffix.lower()
        config_stem = config_file.stem
    else:
        config_match_status = "not_matched_manual_review_needed"
        config_suffix = ""
        config_stem = ""

    # Auto-Fire Module file (only relevant in bottle mode).
    afm_file = find_afm_for_cast(raw_file) if APPLY_BOTTLES else None
    if APPLY_BOTTLES and afm_file is None:
        print(f"NOTE: APPLY_BOTTLES on but no .afm found for {raw_file.stem}; "
              "this cast will be processed profile-only (no bottle file).")

    inventory_records.append({
        "cast_id": raw_file.stem,
        "raw_suffix": raw_file.suffix.lower(),
        "raw_file": str(raw_file),
        "config_match_status": config_match_status,
        "config_stem": config_stem,
        "config_suffix": config_suffix,
        "config_file": str(config_file) if config_file else "",
        "afm_file": str(afm_file) if afm_file else "",
        "raw_size_kb": round(raw_stat.st_size / 1024, 2),
        "raw_date_modified": datetime.fromtimestamp(raw_stat.st_mtime).isoformat(timespec="seconds"),
    })

inventory = pd.DataFrame(inventory_records)
inventory.to_csv(OUTPUT_ROOT / "01_raw_file_inventory.csv", index=False, encoding="utf-8-sig")

print(inventory)
print(inventory["config_match_status"].value_counts(dropna=False))


# ==========================================================================
# 5C. Stop if raw/config matching is unsafe
# ==========================================================================


unmatched = inventory[inventory["config_match_status"] != "matched"].copy()
duplicate_cast_ids = inventory[inventory.duplicated(subset=["cast_id"], keep=False)].copy()

if not unmatched.empty:
    unmatched.to_csv(OUTPUT_ROOT / "01_unmatched_raw_files.csv", index=False, encoding="utf-8-sig")
    print(unmatched)
    raise FileNotFoundError(
        "Some raw files could not be matched to a configuration file.\n\n"
        "Do not run official SeaBird processing yet.\n"
        "Fix the raw to configuration file matching first.\n\n"
        f"Review this file:\n{OUTPUT_ROOT / '01_unmatched_raw_files.csv'}"
    )

if not duplicate_cast_ids.empty:
    duplicate_cast_ids.to_csv(OUTPUT_ROOT / "01_duplicate_cast_ids.csv", index=False, encoding="utf-8-sig")
    print(duplicate_cast_ids)
    raise ValueError(
        "Duplicate cast IDs were found.\n\n"
        "Rename files or place them in separate processing batches so outputs do not overwrite each other.\n\n"
        f"Review this file:\n{OUTPUT_ROOT / '01_duplicate_cast_ids.csv'}"
    )

print("Raw/config matching passed.")
print(f"Matched raw files: {len(inventory)}")


# ==========================================================================
# 5D. Prepare the no-space SeaBird working folder
# ==========================================================================


work_inventory = prepare_no_space_work_folder(
    inventory=inventory,
    clean_existing_work_folder=CLEAN_WORK_FOLDER_FIRST,
)

print(work_inventory)

print("No-space SeaBird working folder is ready.")
print(f"Working root: {SBE_WORK_ROOT}")
print(f"Working PSA folder: {SBE_WORK_PSA_ROOT}")
print(f"Working raw folder: {SBE_WORK_RAW_ROOT}")
print(f"Working output folder: {SBE_WORK_OUTPUT_ROOT}")
print(f"CLEAN_WORK_FOLDER_FIRST: {CLEAN_WORK_FOLDER_FIRST}")


# ==========================================================================
# 5E. Validate selected and working XMLCON files before running SeaBird
# ==========================================================================


xmlcon_check_records = []

for _, row in work_inventory.iterrows():
    cast_id = row["cast_id"]
    paths_to_check = [
        ("source_config_file", Path(row["source_config_file"])),
        ("work_config_file", Path(row["work_config_file"])),
        ("command_config_file", Path(row.get("command_config_file", row["work_config_file"]))),
    ]

    seen = set()
    for role, candidate in paths_to_check:
        key = (role, str(candidate).lower())
        if key in seen:
            continue
        seen.add(key)

        exists = candidate.exists()
        size_bytes = candidate.stat().st_size if exists else None
        ok, reason = is_probably_valid_seabird_config(candidate) if exists else (False, "missing")

        try:
            preview = " ".join(candidate.read_text(encoding="utf-8", errors="replace").split()[:30]) if exists else ""
        except Exception:
            preview = ""

        xmlcon_check_records.append({
            "cast_id": cast_id,
            "role": role,
            "candidate": str(candidate),
            "exists": exists,
            "size_bytes": size_bytes,
            "looks_like_valid_seabird_config": ok,
            "reason": reason,
            "preview_first_words": preview[:250],
        })

xmlcon_alias_check = pd.DataFrame(xmlcon_check_records)
xmlcon_alias_check.to_csv(OUTPUT_ROOT / "01_xmlcon_selected_config_check.csv", index=False, encoding="utf-8-sig")

print(xmlcon_alias_check)

bad_xmlcon_files = xmlcon_alias_check[
    (xmlcon_alias_check["exists"] == False)
    | (xmlcon_alias_check["looks_like_valid_seabird_config"] == False)
].copy()

if not bad_xmlcon_files.empty:
    print("A selected configuration file is missing or does not look like a valid SeaBird instrument configuration file.")
    print(f"Review: {OUTPUT_ROOT / '01_xmlcon_selected_config_check.csv'}")
    print(bad_xmlcon_files)
    raise ValueError(
        "Invalid or missing XMLCON/CON content detected before running DatCnv.\n\n"
        "Use the exact .xmlcon or .con file exported from SeaBird for this CTD package."
    )

print("Selected XMLCON/CON check completed.")
print(f"Review file: {OUTPUT_ROOT / '01_xmlcon_selected_config_check.csv'}")


# ==========================================================================
# 5F. Diagnose PSA contents for hardcoded paths and append flags
# ==========================================================================

import xml.etree.ElementTree as ET

def inspect_psa(psa_path: Path) -> Dict[str, Any]:
    """Pull the fields most likely to make a PSA hostile to CLI overrides."""
    info: Dict[str, Any] = {
        "psa": psa_path.name,
        "OutputDir": "",
        "OutputFile": "",
        "AppendOutputFile": "",
        "NameAppend": "",
        "InputDir": "",
        "warnings": "",
    }
    try:
        tree = ET.parse(psa_path)
        root = tree.getroot()
        for elem in root.iter():
            tag = elem.tag
            val = elem.attrib.get("value", elem.text or "")
            if tag in info and info[tag] == "":
                info[tag] = str(val).strip()
    except Exception as exc:
        info["warnings"] = f"parse_error: {exc!r}"
        return info

    warnings = []
    if info["OutputDir"] and info["OutputDir"] not in {".", ""}:
        warnings.append("OutputDir is hardcoded - /o may be ignored")
    if info["OutputFile"]:
        warnings.append("OutputFile is set - /f may be ignored or appended")
    if info["AppendOutputFile"] not in {"", "0"}:
        warnings.append("AppendOutputFile=1 - SBE will append a suffix to the INPUT stem")
    if info["NameAppend"]:
        warnings.append(f"NameAppend={info['NameAppend']!r} - added to every output name")
    info["warnings"] = "; ".join(warnings)
    return info

psa_diag_records = []
for psa_path in sorted(SBE_WORK_PSA_ROOT.glob("*.psa")):
    psa_diag_records.append(inspect_psa(psa_path))

psa_diag = pd.DataFrame(psa_diag_records)
psa_diag.to_csv(OUTPUT_ROOT / "01_psa_diagnostic.csv", index=False, encoding="utf-8-sig")
print(psa_diag)

problem_psas = psa_diag[psa_diag["warnings"] != ""]
if not problem_psas.empty:
    print()
    print("One or more PSA files have hardcoded settings that may override the CLI:")
    print("Open each one in SBE Data Processing GUI, set 'Output file' to use the input")
    print("directory and base name (no append, no hardcoded path), and save.")
    print()
    print("This is the most common cause of return_code=0 + missing-output failures")
    print("(see SBE Data Processing User's Manual, 'Running modules from the command line').")
else:
    print("No problematic hardcoded settings detected in PSAs.")


# ==========================================================================
# 6. Run SBE processing sequence
# ==========================================================================

processing_records: List[Dict[str, Any]] = []
deliverable_records: List[Dict[str, Any]] = []

OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
SBE_WORK_OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
L1_CTD_ROOT.mkdir(parents=True, exist_ok=True)
L2_DERIVED.mkdir(parents=True, exist_ok=True)

# Guard FIRST. If Section 5D was not run, the no-space PSA folder will not
# contain the copied PSA files and the command builder cannot be trusted.
if "work_inventory" not in globals() or work_inventory.empty:
    raise RuntimeError(
        "work_inventory does not exist or is empty. "
        "Run Section 5D before running Section 6."
    )

linear_modules = enabled_linear_modules()
binavg_modules = enabled_binavg_branches()
ascii_modules = enabled_ascii_branches()
bottle_modules = enabled_bottle_branches()

all_modules_for_lookup = linear_modules + binavg_modules + ascii_modules + bottle_modules

exe_lookup: Dict[str, Path] = {}
psa_lookup: Dict[str, Path] = {}

for module in all_modules_for_lookup:
    if module.get("processor"):
        continue  # non-SBE Python step: no exe/PSA lookup
    exe_lookup[module["name"]] = find_executable(module["exe"])
    psa_lookup[module["name"]] = find_work_psa(module)

unmatched_inventory = inventory[inventory["config_match_status"] != "matched"].copy()
if not unmatched_inventory.empty:
    print(unmatched_inventory)
    raise FileNotFoundError("Section 6 stopped because some raw files do not have matched configuration files.")

stop_entire_batch = False

for _, file_row in inventory.iterrows():
    if stop_entire_batch:
        break

    cast_id = safe_name(file_row["cast_id"])
    match = work_inventory.loc[work_inventory["cast_id"] == cast_id]

    if match.empty:
        processing_records.append({
            "cast_id": cast_id,
            "module": "all",
            "description": "All modules skipped because no working copy was available",
            "phase": "setup",
            "input_file": "",
            "output_dir": "",
            "expected_output_file": "",
            "actual_output_file": "",
            "psa_file": "",
            "config_file": "",
            "command": "",
            "run_requested": RUN_SBE_COMMANDS,
            "status": "skipped_no_working_copy",
            "return_code": "",
            "log_path": "",
        })
        if STOP_ON_ERROR:
            stop_entire_batch = True
        continue

    work_row = match.iloc[0]
    raw_file = Path(work_row["work_raw_file"])
    work_config_file = Path(work_row["work_config_file"])
    config_file = Path(work_row.get("command_config_file", work_row["work_config_file"]))

    if not raw_file.exists() or not config_file.exists():
        processing_records.append({
            "cast_id": cast_id,
            "module": "all",
            "description": "All modules skipped because working raw or configuration file was missing",
            "phase": "setup",
            "input_file": str(raw_file),
            "output_dir": "",
            "expected_output_file": "",
            "actual_output_file": "",
            "psa_file": "",
            "config_file": str(config_file),
            "command": "",
            "run_requested": RUN_SBE_COMMANDS,
            "status": "skipped_missing_working_input",
            "return_code": "",
            "log_path": "",
        })
        if STOP_ON_ERROR:
            stop_entire_batch = True
        continue

    cast_output_dir = SBE_WORK_OUTPUT_ROOT / "per_cast_sbe_outputs" / cast_id
    stage_dirs = {
        "raw_copy": cast_output_dir / "00_raw_copy",
        "logs": cast_output_dir / "logs",
        "commands": cast_output_dir / "commands",
    }
    for folder in stage_dirs.values():
        folder.mkdir(parents=True, exist_ok=True)

    if COPY_INPUT_FILES_TO_CAST_FOLDER:
        shutil.copy2(raw_file, stage_dirs["raw_copy"] / raw_file.name)
        shutil.copy2(config_file, stage_dirs["raw_copy"] / config_file.name)
        if work_config_file.exists() and work_config_file.resolve() != config_file.resolve():
            shutil.copy2(work_config_file, stage_dirs["raw_copy"] / work_config_file.name)

    cast_commands: List[str] = []
    cast_failed = False
    datcnv_bottle_mode = False        # DatCnv ran with the bottle PSA (cast has an .afm)
    bottle_datcnv_failed = False      # ... and wrote nothing, so the cast was converted again in profile mode

    # ------------------------------------------------------------------
    # A. Linear sequence: DatCnv > Filter > AlignCTD > CellTM > Section(py) > LoopEdit > Derive
    #    Filter/CellTM/Section are gated by APPLY_* flags. Section runs in Python.
    # ------------------------------------------------------------------
    current_input = raw_file
    derived_unbinned_output: Optional[Path] = None

    for module in linear_modules:
        module_name = module["name"]

        # ------------------------------------------------------------------
        # Non-SBE Python step (Section). Runs in-process, no binary/PSA.
        # ------------------------------------------------------------------
        if module.get("processor") == "python_section":
            module_output_dir = Path(module["output_folder"])
            module_output_dir.mkdir(parents=True, exist_ok=True)
            output_file = module_output_file_for_cast(module, cast_id)
            expected_output_path = module_output_dir / output_file
            log_path = stage_dirs["logs"] / f"{module_name}.log"

            record = {
                "cast_id": cast_id,
                "module": module_name,
                "description": module["description"],
                "phase": "linear",
                "input_file": str(current_input),
                "output_dir": str(module_output_dir),
                "expected_output_file": str(expected_output_path),
                "actual_output_file": "",
                "psa_file": "(python:section)",
                "config_file": "",
                "command": f"python_section({current_input.name} -> {output_file})",
                "command_working_dir": str(module_output_dir),
                "run_requested": RUN_SBE_COMMANDS,
                "status": "planned_not_run",
                "return_code": "",
                "log_path": str(log_path),
            }
            cast_commands.append(record["command"])

            if RUN_SBE_COMMANDS:
                print(f"Running {module_name} (python) for {cast_id}")
                try:
                    info = section_cnv(current_input, expected_output_path)
                    log_path.write_text(
                        "Python Section step\n"
                        f"input:  {current_input}\n"
                        f"output: {expected_output_path}\n"
                        + "\n".join(f"{k}: {v}" for k, v in info.items()) + "\n",
                        encoding="utf-8",
                    )
                    record["status"] = "success"
                    record["return_code"] = 0
                    record["actual_output_file"] = str(expected_output_path)
                    current_input = expected_output_path
                except Exception as sec_err:
                    record["status"] = "failed_or_output_missing"
                    record["return_code"] = 1
                    log_path.write_text(f"Python Section step FAILED\n{sec_err!r}\n", encoding="utf-8")
                    cast_failed = True
                    processing_records.append(record)
                    print(f"Problem while running {module_name} for {cast_id}: {sec_err!r}")
                    if STOP_ON_ERROR:
                        stop_entire_batch = True
                        print("Stopping because STOP_ON_ERROR is True.")
                    break
            else:
                current_input = expected_output_path
                record["actual_output_file"] = str(expected_output_path)

            processing_records.append(record)
            continue

        exe_path = exe_lookup[module_name]
        psa_file = psa_lookup[module_name]

        # Shallow-cast Loop Edit (Leah, Oct 2026): a cast shallower than SHALLOW_CAST_MAX_DB uses the
        # fixed-minimum-velocity PSA (06b) instead of percent-of-mean (06a). Percent-of-mean over-flags
        # the slow, variable descent of a short shelf cast; fixed min velocity flags only genuine
        # stalls/reversals, keeping far more of the profile while still removing heave contamination.
        if module_name == "06_loopedit":
            _pmax = _cast_max_pressure(current_input)
            if _pmax is not None and _pmax < SHALLOW_CAST_MAX_DB:
                _cand = SBE_WORK_PSA_ROOT / SHALLOW_LOOPEDIT_PSA
                if _cand.exists():
                    psa_file = _cand
                    print(f"{cast_id}: shallow ({_pmax:.1f} db) -> Loop Edit fixed min velocity ({SHALLOW_LOOPEDIT_PSA}).")
                else:
                    print(f"{cast_id}: shallow ({_pmax:.1f} db) but {SHALLOW_LOOPEDIT_PSA} not staged; using default Loop Edit.")

        # DatCnv in bottle mode: only casts that HAVE an .afm use the bottle PSA
        # (Create both + AFM). Casts without an .afm fall back to the profile PSA,
        # otherwise DatCnv halts looking for a bottle-fire file that does not exist.
        if module_name == "01_datcnv" and APPLY_BOTTLES:
            cast_has_afm = bool(str(work_row.get("work_afm_file", "")).strip())
            chosen = "01_datcnv_bottles.psa" if cast_has_afm else "01_datcnv.psa"
            candidate = SBE_WORK_PSA_ROOT / chosen
            if candidate.exists():
                psa_file = candidate
                datcnv_bottle_mode = cast_has_afm
            elif not cast_has_afm:
                # Never run bottle-mode DatCnv on a cast with no .afm: it would hang on the missing AFM.
                raise FileNotFoundError(
                    f"{cast_id}: no .afm and the profile fallback {candidate} is missing from the work "
                    f"folder. Refusing to run bottle-mode DatCnv (it would hang). Check that psa/ has a "
                    f"DatCnv PSA (01_datcnv.psa, a .bak of it, or 01_datcnv_bottles.psa).")
            if not cast_has_afm:
                print(f"{cast_id}: no .afm -> DatCnv in profile mode (.cnv only, no bottle file).")

        module_output_dir = Path(module["output_folder"])
        module_output_dir.mkdir(parents=True, exist_ok=True)

        output_file = module_output_file_for_cast(module, cast_id)
        expected_output_path = module_output_dir / output_file

        if RUN_SBE_COMMANDS and expected_output_path.exists():
            expected_output_path.unlink()

        command = build_sbe_command(
            exe_path=exe_path,
            input_file=current_input,
            output_dir=module_output_dir,
            output_file=output_file,
            psa_file=psa_file,
            config_file=config_file if module.get("needs_config", False) else None,
            extra_args=module.get("extra_args", []),
        )

        command_text = command_to_text(command)
        cast_commands.append(command_text)
        log_path = stage_dirs["logs"] / f"{module_name}.log"

        record = {
            "cast_id": cast_id,
            "module": module_name,
            "description": module["description"],
            "phase": "linear",
            "input_file": str(current_input),
            "output_dir": str(module_output_dir),
            "expected_output_file": str(expected_output_path),
            "actual_output_file": "",
            "psa_file": str(psa_file),
            "config_file": str(config_file) if module.get("needs_config", False) else "",
            "command": command_text,
            "command_working_dir": str(current_input.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent),
            "run_requested": RUN_SBE_COMMANDS,
            "status": "planned_not_run",
            "return_code": "",
            "log_path": str(log_path),
        }

        if RUN_SBE_COMMANDS:
            print(f"Running {module_name} for {cast_id}")
            command_working_dir = current_input.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent
            module_started_at = datetime.now()

            return_code, stdout, stderr = run_command(
                command=command,
                log_path=log_path,
                working_dir=command_working_dir,
                timeout_seconds=MODULE_TIMEOUT_SECONDS,
            )
            record["return_code"] = return_code

            expected_output = find_expected_output(
                output_dir=module_output_dir,
                output_file=output_file,
                started_at=module_started_at,
            )

            # Bottle-mode DatCnv that writes nothing (P45_08_CTD_09: return code 0, no .cnv, no .ros) must not
            # cost the cast its profile. Keep the bottle attempt's log, convert again with the profile PSA
            # (CreateFile=0, never reads the .afm) and let the bottle branch report the missing .ros as a failure.
            if (
                module_name == "01_datcnv"
                and datcnv_bottle_mode
                and not (return_code == 0 and expected_output is not None)
                and (SBE_WORK_PSA_ROOT / "01_datcnv.psa").exists()
            ):
                bottle_log = log_path.with_name(f"{module_name}_bottle_attempt.log")
                if log_path.exists():
                    shutil.copy2(log_path, bottle_log)
                print(f"{cast_id}: bottle-mode DatCnv wrote no output (return code {return_code}); "
                      f"its log is kept as {bottle_log.name}. Converting again in profile mode.")
                bottle_datcnv_failed = True
                psa_file = SBE_WORK_PSA_ROOT / "01_datcnv.psa"
                command = build_sbe_command(
                    exe_path=exe_path,
                    input_file=current_input,
                    output_dir=module_output_dir,
                    output_file=output_file,
                    psa_file=psa_file,
                    config_file=config_file if module.get("needs_config", False) else None,
                    extra_args=module.get("extra_args", []),
                )
                cast_commands.append(command_to_text(command))
                record["command"] = command_to_text(command)
                record["psa_file"] = str(psa_file)
                record["bottle_attempt_log"] = str(bottle_log)
                module_started_at = datetime.now()
                return_code, stdout, stderr = run_command(
                    command=command,
                    log_path=log_path,
                    working_dir=command_working_dir,
                    timeout_seconds=MODULE_TIMEOUT_SECONDS,
                )
                record["return_code"] = return_code
                expected_output = find_expected_output(
                    output_dir=module_output_dir,
                    output_file=output_file,
                    started_at=module_started_at,
                )

            if (
                return_code == 0
                and expected_output is not None
                and expected_output.name != output_file
            ):
                canonical_path = module_output_dir / output_file
                produced = expected_output
                try:
                    expected_output.rename(canonical_path)
                    record["output_renamed_from"] = expected_output.name
                    expected_output = canonical_path
                except OSError as rename_err:
                    record["output_renamed_from"] = (
                        f"FAILED_TO_RENAME:{expected_output.name}:{rename_err}"
                    )
                # DatCnv writes the bottle file (.ros) and bottle log (.bl) under the .cnv's stem, so a name append
                # moves them too. Rename them with the .cnv, or Bottle Summary finds no <cast>.ros (P45_08).
                if module_name == "01_datcnv" and expected_output == canonical_path:
                    companions = []
                    for suffix in (".ros", ".bl"):
                        src = produced.with_suffix(suffix)
                        dst = canonical_path.with_suffix(suffix)
                        if src.exists() and src != dst:
                            try:
                                if dst.exists():
                                    dst.unlink()
                                src.rename(dst)
                                companions.append(f"{src.name}->{dst.name}")
                            except OSError as rename_err:
                                companions.append(f"FAILED_TO_RENAME:{src.name}:{rename_err}")
                    if companions:
                        record["companions_renamed"] = "; ".join(companions)

            if return_code == 0 and expected_output is not None:
                record["status"] = "success"
                if module_name == "01_datcnv" and bottle_datcnv_failed:
                    record["status"] = "success_profile_only"   # listed with the failed steps at the end
                record["actual_output_file"] = str(expected_output)
                current_input = expected_output
                if module_name == FINAL_LINEAR_MODULE_NAME:
                    derived_unbinned_output = expected_output
            else:
                record["status"] = "failed_or_output_missing"
                cast_failed = True
                processing_records.append(record)

                print(f"Problem while running {module_name} for {cast_id}.")
                print(f"  Return code: {return_code}")
                print(f"  Expected output: {expected_output_path}")
                print(f"  Log file: {log_path}")
                if stderr.strip():
                    print("  STDERR excerpt:")
                    for line in stderr.strip().split("\n")[:8]:
                        print(f"    {line[:160]}")
                if stdout.strip() and not stderr.strip():
                    print("  STDOUT excerpt:")
                    for line in stdout.strip().split("\n")[:8]:
                        print(f"    {line[:160]}")

                if STOP_ON_ERROR:
                    stop_entire_batch = True
                    print("Stopping because STOP_ON_ERROR is True.")
                break
        else:
            current_input = expected_output_path
            record["actual_output_file"] = str(expected_output_path)
            if module_name == FINAL_LINEAR_MODULE_NAME:
                derived_unbinned_output = expected_output_path

        processing_records.append(record)

    if cast_failed:
        command_file = stage_dirs["commands"] / f"{cast_id}_sbe_commands.txt"
        command_file.write_text("\n\n".join(cast_commands), encoding="utf-8")
        continue

    if derived_unbinned_output is None:
        raise RuntimeError(
            f"Could not determine the derived unbinned CNV for {cast_id}. "
            f"Expected final linear module: {FINAL_LINEAR_MODULE_NAME}"
        )

    # In v2 the derived unbinned CNV already lives in its canonical L2 home
    # (L2/CTD/Derived). The L1 deliverable is DatCnv's readable
    # full-cast CNV, which 01_datcnv wrote directly to L1/CTD. So there is
    # nothing to mirror here. derived_unbinned_output feeds the bin branches.

    # ------------------------------------------------------------------
    # B. Bin Average branches. Each branch starts from the same derived unbinned CNV.
    # ------------------------------------------------------------------
    binavg_outputs_by_suffix: Dict[str, Path] = {}

    for module in binavg_modules:
        module_name = module["name"]
        exe_path = exe_lookup[module_name]
        psa_file = psa_lookup[module_name]
        module_output_dir = Path(module["output_folder"])
        module_output_dir.mkdir(parents=True, exist_ok=True)

        output_file = module_output_file_for_cast(module, cast_id)
        expected_output_path = module_output_dir / output_file

        if RUN_SBE_COMMANDS and expected_output_path.exists():
            expected_output_path.unlink()

        command = build_sbe_command(
            exe_path=exe_path,
            input_file=derived_unbinned_output,
            output_dir=module_output_dir,
            output_file=output_file,
            psa_file=psa_file,
            config_file=None,
            extra_args=module.get("extra_args", []),
        )

        command_text = command_to_text(command)
        cast_commands.append(command_text)
        log_path = stage_dirs["logs"] / f"{module_name}.log"

        record = {
            "cast_id": cast_id,
            "module": module_name,
            "description": module["description"],
            "phase": "binavg_branch",
            "input_file": str(derived_unbinned_output),
            "output_dir": str(module_output_dir),
            "expected_output_file": str(expected_output_path),
            "actual_output_file": "",
            "psa_file": str(psa_file),
            "config_file": "",
            "command": command_text,
            "command_working_dir": str(derived_unbinned_output.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent),
            "run_requested": RUN_SBE_COMMANDS,
            "status": "planned_not_run",
            "return_code": "",
            "log_path": str(log_path),
        }

        if RUN_SBE_COMMANDS:
            print(f"Running {module_name} for {cast_id}")
            command_working_dir = derived_unbinned_output.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent
            module_started_at = datetime.now()

            return_code, stdout, stderr = run_command(
                command=command,
                log_path=log_path,
                working_dir=command_working_dir,
                timeout_seconds=MODULE_TIMEOUT_SECONDS,
            )
            record["return_code"] = return_code

            expected_output = find_expected_output(
                output_dir=module_output_dir,
                output_file=output_file,
                started_at=module_started_at,
            )

            if (
                return_code == 0
                and expected_output is not None
                and expected_output.name != output_file
            ):
                canonical_path = module_output_dir / output_file
                try:
                    expected_output.rename(canonical_path)
                    record["output_renamed_from"] = expected_output.name
                    expected_output = canonical_path
                except OSError as rename_err:
                    record["output_renamed_from"] = (
                        f"FAILED_TO_RENAME:{expected_output.name}:{rename_err}"
                    )

            if return_code == 0 and expected_output is not None:
                record["status"] = "success"
                record["actual_output_file"] = str(expected_output)
                binavg_outputs_by_suffix[module["output_suffix"]] = expected_output

                audit_binavg_path = OUTPUT_ROOT / "08_binavg_cnv" / module_name / output_file
                copy_with_log(
                    source=expected_output,
                    destination=audit_binavg_path,
                    records=deliverable_records,
                    cast_id=cast_id,
                    product_type=f"audit_copy_{module_name}",
                )
            else:
                record["status"] = "failed_or_output_missing"
                cast_failed = True
                processing_records.append(record)

                print(f"Problem while running {module_name} for {cast_id}.")
                print(f"  Return code: {return_code}")
                print(f"  Expected output: {expected_output_path}")
                print(f"  Log file: {log_path}")
                if stderr.strip():
                    print("  STDERR excerpt:")
                    for line in stderr.strip().split("\n")[:8]:
                        print(f"    {line[:160]}")
                if stdout.strip() and not stderr.strip():
                    print("  STDOUT excerpt:")
                    for line in stdout.strip().split("\n")[:8]:
                        print(f"    {line[:160]}")

                if STOP_ON_ERROR:
                    stop_entire_batch = True
                    print("Stopping because STOP_ON_ERROR is True.")
                break
        else:
            record["actual_output_file"] = str(expected_output_path)
            binavg_outputs_by_suffix[module["output_suffix"]] = expected_output_path

        processing_records.append(record)

    if cast_failed:
        command_file = stage_dirs["commands"] / f"{cast_id}_sbe_commands.txt"
        command_file.write_text("\n\n".join(cast_commands), encoding="utf-8")
        continue

    # ------------------------------------------------------------------
    # C. ASCII Out branches. Each ASCII branch reads the matching binned CNV.
    # ------------------------------------------------------------------
    for module in ascii_modules:
        module_name = module["name"]
        exe_path = exe_lookup[module_name]
        psa_file = psa_lookup[module_name]
        module_output_dir = Path(module["output_folder"])
        module_output_dir.mkdir(parents=True, exist_ok=True)

        input_file = Path(module["input_folder"]) / f"{cast_id}{module['input_suffix']}"
        output_file = module_output_file_for_cast(module, cast_id)
        expected_output_path = module_output_dir / output_file

        if RUN_SBE_COMMANDS and expected_output_path.exists():
            expected_output_path.unlink()

        command = build_sbe_command(
            exe_path=exe_path,
            input_file=input_file,
            output_dir=module_output_dir,
            output_file=output_file,
            psa_file=psa_file,
            config_file=None,
            extra_args=module.get("extra_args", []),
        )

        command_text = command_to_text(command)
        cast_commands.append(command_text)
        log_path = stage_dirs["logs"] / f"{module_name}.log"

        record = {
            "cast_id": cast_id,
            "module": module_name,
            "description": module["description"],
            "phase": "ascii_branch",
            "input_file": str(input_file),
            "output_dir": str(module_output_dir),
            "expected_output_file": str(expected_output_path),
            "actual_output_file": "",
            "psa_file": str(psa_file),
            "config_file": "",
            "command": command_text,
            "command_working_dir": str(input_file.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent),
            "run_requested": RUN_SBE_COMMANDS,
            "status": "planned_not_run",
            "return_code": "",
            "log_path": str(log_path),
        }

        if RUN_SBE_COMMANDS:
            if not input_file.exists():
                record["status"] = "skipped_missing_ascii_input"
                record["return_code"] = ""
                cast_failed = True
                processing_records.append(record)
                print(f"Skipping {module_name} because input does not exist: {input_file}")
                if STOP_ON_ERROR:
                    stop_entire_batch = True
                break

            print(f"Running {module_name} for {cast_id}")
            command_working_dir = input_file.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent
            module_started_at = datetime.now()

            return_code, stdout, stderr = run_command(
                command=command,
                log_path=log_path,
                working_dir=command_working_dir,
                timeout_seconds=MODULE_TIMEOUT_SECONDS,
            )
            record["return_code"] = return_code

            expected_output = find_expected_output(
                output_dir=module_output_dir,
                output_file=output_file,
                started_at=module_started_at,
            )

            if (
                return_code == 0
                and expected_output is not None
                and expected_output.name != output_file
            ):
                canonical_path = module_output_dir / output_file
                try:
                    expected_output.rename(canonical_path)
                    record["output_renamed_from"] = expected_output.name
                    expected_output = canonical_path
                except OSError as rename_err:
                    record["output_renamed_from"] = (
                        f"FAILED_TO_RENAME:{expected_output.name}:{rename_err}"
                    )

            if return_code == 0 and expected_output is not None:
                record["status"] = "success"
                record["actual_output_file"] = str(expected_output)

                audit_ascii_path = OUTPUT_ROOT / "09_ascii_csv" / module_name / output_file
                copy_with_log(
                    source=expected_output,
                    destination=audit_ascii_path,
                    records=deliverable_records,
                    cast_id=cast_id,
                    product_type=f"audit_copy_{module_name}",
                )
            else:
                record["status"] = "failed_or_output_missing"
                cast_failed = True
                processing_records.append(record)

                print(f"Problem while running {module_name} for {cast_id}.")
                print(f"  Return code: {return_code}")
                print(f"  Expected output: {expected_output_path}")
                print(f"  Log file: {log_path}")
                if stderr.strip():
                    print("  STDERR excerpt:")
                    for line in stderr.strip().split("\n")[:8]:
                        print(f"    {line[:160]}")
                if stdout.strip() and not stderr.strip():
                    print("  STDOUT excerpt:")
                    for line in stdout.strip().split("\n")[:8]:
                        print(f"    {line[:160]}")

                if STOP_ON_ERROR:
                    stop_entire_batch = True
                    print("Stopping because STOP_ON_ERROR is True.")
                break
        else:
            record["actual_output_file"] = str(expected_output_path)

        processing_records.append(record)

    if cast_failed:
        command_file = stage_dirs["commands"] / f"{cast_id}_sbe_commands.txt"
        command_file.write_text("\n\n".join(cast_commands), encoding="utf-8")
        continue

    # ------------------------------------------------------------------
    # D. Bottle branch (only in bottle mode, and only for casts that had an .afm).
    #    Reads the <cast>.ros DatCnv wrote in "create both" mode -> <cast>.btl.
    # ------------------------------------------------------------------
    cast_has_afm = bool(str(work_row.get("work_afm_file", "")).strip())
    for module in bottle_modules:
        if not cast_has_afm:
            print(f"Bottle branch skipped for {cast_id}: no .afm staged for this cast.")
            break

        module_name = module["name"]
        exe_path = exe_lookup[module_name]
        psa_file = psa_lookup[module_name]
        module_output_dir = Path(module["output_folder"])
        module_output_dir.mkdir(parents=True, exist_ok=True)

        input_file = Path(module["input_folder"]) / f"{cast_id}{module['input_suffix']}"
        output_file = module_output_file_for_cast(module, cast_id)
        expected_output_path = module_output_dir / output_file

        if RUN_SBE_COMMANDS and expected_output_path.exists():
            expected_output_path.unlink()

        command = build_sbe_command(
            exe_path=exe_path,
            input_file=input_file,
            output_dir=module_output_dir,
            output_file=output_file,
            psa_file=psa_file,
            config_file=None,
            extra_args=module.get("extra_args", []),
        )

        command_text = command_to_text(command)
        cast_commands.append(command_text)
        log_path = stage_dirs["logs"] / f"{module_name}.log"

        record = {
            "cast_id": cast_id,
            "module": module_name,
            "description": module["description"],
            "phase": "bottle_branch",
            "input_file": str(input_file),
            "output_dir": str(module_output_dir),
            "expected_output_file": str(expected_output_path),
            "actual_output_file": "",
            "psa_file": str(psa_file),
            "config_file": "",
            "command": command_text,
            "command_working_dir": str(input_file.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent),
            "run_requested": RUN_SBE_COMMANDS,
            "status": "planned_not_run",
            "return_code": "",
            "log_path": str(log_path),
        }

        if RUN_SBE_COMMANDS:
            if not input_file.exists():
                # This branch runs only for casts with an .afm, so DatCnv was asked for a .ros. A missing one is a
                # failure (bottle-mode DatCnv failed, or the .ros went under another name), not "no firings".
                near = sorted(p.name for p in input_file.parent.glob(f"{cast_id}*.ros"))
                record["status"] = "failed_no_ros"
                record["ros_candidates"] = "; ".join(near)
                processing_records.append(record)
                if bottle_datcnv_failed:
                    why = ("bottle-mode DatCnv wrote nothing (the profile was converted instead); "
                           "see logs/01_datcnv_bottle_attempt.log")
                elif near:
                    why = f"found {', '.join(near)} instead (a name append in the DatCnv PSA?)"
                else:
                    why = "DatCnv wrote no .ros although the cast has an .afm; check the .afm and the 01_datcnv log"
                print(f"Bottle Summary FAILED for {cast_id}: no {input_file.name}. {why}.")
                continue

            print(f"Running {module_name} for {cast_id}")
            command_working_dir = input_file.parent if RUN_FROM_INPUT_FILE_FOLDER else exe_path.parent
            module_started_at = datetime.now()
            return_code, stdout, stderr = run_command(command=command, log_path=log_path, working_dir=command_working_dir, timeout_seconds=MODULE_TIMEOUT_SECONDS)
            record["return_code"] = return_code

            expected_output = find_expected_output(module_output_dir, output_file, started_at=module_started_at)
            if return_code == 0 and expected_output is not None:
                # Bottle Summary writes the name in lower case (p45_08_ctd_03.btl). Windows paths compare without
                # case, so the path above already "matches"; read the name actually on disk instead. The cast id
                # is the join key downstream, so restore its case (via a temporary name, safe for a case-only
                # rename on any file system).
                on_disk = next((p for p in module_output_dir.iterdir() if p.name.lower() == output_file.lower()), None)
                if on_disk is not None and on_disk.name != output_file:
                    try:
                        tmp = on_disk.with_name(on_disk.name + ".renaming")
                        on_disk.rename(tmp)
                        tmp.rename(module_output_dir / output_file)
                        record["output_renamed_from"] = on_disk.name
                        expected_output = module_output_dir / output_file
                    except OSError as rename_err:
                        record["output_renamed_from"] = f"FAILED_TO_RENAME:{on_disk.name}:{rename_err}"
            if return_code == 0 and expected_output is not None:
                record["status"] = "success"
                record["actual_output_file"] = str(expected_output)
                copy_with_log(
                    source=expected_output,
                    destination=OUTPUT_ROOT / "10_bottle" / module_name / output_file,
                    records=deliverable_records,
                    cast_id=cast_id,
                    product_type=f"audit_copy_{module_name}",
                )
            else:
                record["status"] = "failed_or_output_missing"
                processing_records.append(record)
                print(f"Problem while running {module_name} for {cast_id}. Return code: {return_code}. Log: {log_path}")
                if STOP_ON_ERROR:
                    stop_entire_batch = True
                    print("Stopping because STOP_ON_ERROR is True.")
                break
        else:
            record["actual_output_file"] = str(expected_output_path)

        processing_records.append(record)

    command_file = stage_dirs["commands"] / f"{cast_id}_sbe_commands.txt"
    command_file.write_text("\n\n".join(cast_commands), encoding="utf-8")

    cast_summary = {
        "cast_id": cast_id,
        "source_raw_file": str(file_row["raw_file"]),
        "source_config_file": str(file_row["config_file"]),
        "work_raw_file": str(raw_file),
        "work_config_file": str(work_config_file),
        "command_config_file": str(config_file),
        "cast_output_dir": str(cast_output_dir),
        "commands_file": str(command_file),
        "run_requested": RUN_SBE_COMMANDS,
        "cast_status": "failed" if cast_failed else "planned" if not RUN_SBE_COMMANDS else "completed",
    }
    pd.DataFrame([cast_summary]).to_csv(
        cast_output_dir / f"{cast_id}_cast_summary.csv",
        index=False,
        encoding="utf-8-sig",
    )

processing_log = pd.DataFrame(processing_records)
processing_log.to_csv(OUTPUT_ROOT / "02_sbe_processing_command_log.csv", index=False, encoding="utf-8-sig")

deliverables_log = pd.DataFrame(deliverable_records)
deliverables_log.to_csv(OUTPUT_ROOT / "02_l1_deliverables_copy_log.csv", index=False, encoding="utf-8-sig")

print(processing_log)

if not deliverables_log.empty:
    print(deliverables_log)

if RUN_SBE_COMMANDS:
    failed_steps = processing_log[
        processing_log["status"].isin(["failed_or_output_missing", "skipped_missing_ascii_input",
                                       "failed_no_ros", "success_profile_only"])
    ].copy()
    if failed_steps.empty:
        print("SBE processing completed with no failed module records.")
    else:
        failed_steps.to_csv(OUTPUT_ROOT / "02_failed_sbe_processing_steps.csv", index=False, encoding="utf-8-sig")
        print(failed_steps)
        print("Some SBE processing steps failed or did not produce the expected output.")
        print(f"Review: {OUTPUT_ROOT / '02_failed_sbe_processing_steps.csv'}")
else:
    print("Dry run complete. No Sea-Bird commands were executed.")
    print("Review the command log before setting RUN_SBE_COMMANDS = True.")

print(f"Processing log written to: {OUTPUT_ROOT / '02_sbe_processing_command_log.csv'}")
print(f"Deliverables copy log written to: {OUTPUT_ROOT / '02_l1_deliverables_copy_log.csv'}")


# ==========================================================================
# 7. Review L1 deliverables
# ==========================================================================

deliverable_index_records: List[Dict[str, Any]] = []

# v2 product map: L1 readable CNV + the two L2 binned products (+ optional ASCII).
expected_products = [
    ("L1_cnv_full",    L1_CTD_ROOT,            ".cnv"),
    ("L2_cnv_1m_down", L2_1M_DOWN,             "_1m_down.cnv"),
    ("L2_cnv_1s_full", L2_1S,                  "_1s.cnv"),
]
if RUN_ASCII_OUT:
    expected_products += [
        ("L2_ascii_1m_down", L2_1M_DOWN / "asc_semicolon", "_1m_down_ascii.asc"),
        ("L2_ascii_1s_full", L2_1S / "asc_semicolon",      "_1s_ascii.asc"),
    ]
if APPLY_BOTTLES:
    expected_products += [
        ("L1_ros_bottle", L1_CTD_ROOT, ".ros"),   # raw bottle-fire scans from DatCnv
    ]
    if RUN_BOTTLE_SUMMARY and _BOTTLESUM_PSA_PRESENT:
        expected_products += [
            ("L2_btl_summary", L2_BOTTLE, ".btl"),  # bottle summary
        ]

# Bottle products are expected only from casts with an .afm; a profile-only cast has no .ros to summarise.
_afm_casts = set()
if "work_inventory" in globals() and "work_afm_file" in work_inventory.columns:
    _has_afm = work_inventory["work_afm_file"].fillna("").astype(str).str.strip() != ""
    _afm_casts = set(work_inventory.loc[_has_afm, "cast_id"].map(safe_name))

for cast_id in inventory["cast_id"].map(safe_name).tolist():
    for product_name, product_folder, product_suffix in expected_products:
        if product_name in ("L1_ros_bottle", "L2_btl_summary") and cast_id not in _afm_casts:
            continue
        expected_path = product_folder / f"{cast_id}{product_suffix}"
        deliverable_index_records.append({
            "cast_id": cast_id,
            "product_name": product_name,
            "expected_path": str(expected_path),
            "exists": expected_path.exists(),
            "size_bytes": expected_path.stat().st_size if expected_path.exists() else None,
            "run_requested": RUN_SBE_COMMANDS,
        })

deliverable_index = pd.DataFrame(deliverable_index_records)
deliverable_index.to_csv(
    OUTPUT_ROOT / "03_l1_l2_deliverable_index.csv",
    index=False,
    encoding="utf-8-sig",
)

print(deliverable_index)

if RUN_SBE_COMMANDS:
    missing = deliverable_index[deliverable_index["exists"] == False]
    if missing.empty:
        print("All expected L1/L2 deliverables are present.")
    else:
        missing.to_csv(OUTPUT_ROOT / "03_missing_deliverables.csv", index=False, encoding="utf-8-sig")
        print(missing)
        print(f"Some deliverables are missing. Review: {OUTPUT_ROOT / '03_missing_deliverables.csv'}")


# ==========================================================================
# 8. Save summary workbook and README
# ==========================================================================

summary_xlsx = OUTPUT_ROOT / "sbe_terminal_processing_summary.xlsx"
readme_path = OUTPUT_ROOT / "README_sbe_terminal_processing.md"
OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)


def variable_exists(name: str) -> bool:
    return name in globals() and globals()[name] is not None


def get_dataframe_if_exists(name: str) -> Optional[pd.DataFrame]:
    if not variable_exists(name):
        return None
    value = globals()[name]
    return value if isinstance(value, pd.DataFrame) else None


def add_sheet_if_available(writer: pd.ExcelWriter, df_name: str, sheet_name: str) -> bool:
    df = get_dataframe_if_exists(df_name)
    if df is None:
        return False
    df.to_excel(writer, sheet_name=sheet_name[:31], index=False)
    return True


write_markdown_readme(
    output_root=OUTPUT_ROOT,
    module_validation_df=module_validation_df if variable_exists("module_validation_df") else None,
)

written_sheets: List[str] = []

try:
    with pd.ExcelWriter(summary_xlsx, engine="openpyxl") as writer:
        sheet_plan = [
            ("module_validation_df", "module_preflight"),
            ("preflight", "preflight"),
            ("config_inventory", "config_inventory"),
            ("inventory", "raw_inventory"),
            ("work_inventory", "working_copy_inventory"),
            ("processing_log", "processing_log"),
            ("deliverables_log", "deliverables_copy_log"),
            ("deliverable_index", "l1_deliverable_index"),
            ("failed_steps", "failed_steps"),
        ]

        for df_name, sheet_name in sheet_plan:
            was_written = add_sheet_if_available(writer=writer, df_name=df_name, sheet_name=sheet_name)
            if was_written:
                written_sheets.append(sheet_name[:31])

        run_summary_records = [
            {"item": "generated_on", "value": datetime.now().isoformat(timespec="seconds")},
            {"item": "ctd_root", "value": str(CTD_ROOT)},
            {"item": "raw_input_root", "value": str(RAW_INPUT_ROOT)},
            {"item": "cruise_id", "value": CRUISE_ID},
            {"item": "l1_ctd_root", "value": str(L1_CTD_ROOT)},
            {"item": "l2_derived", "value": str(L2_DERIVED)},
            {"item": "l2_1m_down", "value": str(L2_1M_DOWN)},
            {"item": "l2_1s", "value": str(L2_1S)},
            {"item": "psa_root", "value": str(PSA_ROOT)},
            {"item": "sbe_bin_dir", "value": str(SBE_BIN_DIR)},
            {"item": "sbe_work_root", "value": str(SBE_WORK_ROOT)},
            {"item": "sbe_work_output_root", "value": str(SBE_WORK_OUTPUT_ROOT)},
            {"item": "output_root", "value": str(OUTPUT_ROOT)},
            {"item": "test_single_cast_only", "value": str(TEST_SINGLE_CAST_ONLY)},
            {"item": "test_cast_id", "value": str(TEST_CAST_ID)},
            {"item": "run_ascii_out", "value": str(RUN_ASCII_OUT)},
            {"item": "run_sbe_commands", "value": str(RUN_SBE_COMMANDS)},
            {"item": "user_supplied_xmlcon", "value": str(USER_SUPPLIED_XMLCON)},
            {"item": "use_original_user_xmlcon_for_command", "value": str(USE_ORIGINAL_USER_XMLCON_FOR_COMMAND)},
            {"item": "create_cast_config_alias", "value": str(CREATE_CAST_CONFIG_ALIAS)},
            {"item": "use_local_input_and_config_names", "value": str(USE_LOCAL_INPUT_AND_CONFIG_NAMES)},
            {"item": "copy_input_files_to_cast_folder", "value": str(COPY_INPUT_FILES_TO_CAST_FOLDER)},
            {"item": "clean_work_folder_first", "value": str(CLEAN_WORK_FOLDER_FIRST)},
            {"item": "stop_on_error", "value": str(STOP_ON_ERROR)},
            {"item": "final_linear_module_name", "value": str(FINAL_LINEAR_MODULE_NAME)},
            {"item": "summary_workbook", "value": str(summary_xlsx)},
            {"item": "readme", "value": str(readme_path)},
            {"item": "sheets_written", "value": ", ".join(written_sheets)},
        ]
        pd.DataFrame(run_summary_records).to_excel(writer, sheet_name="run_summary", index=False)

    print("Summary workbook saved:")
    print(summary_xlsx)

    print("\nSheets written:")
    for sheet in written_sheets:
        print(f"  {sheet}")
    print("  run_summary")

except Exception as error:
    print("Could not write the Excel summary workbook.")
    print(error)
    print("CSV logs and README were still written to OUTPUT_ROOT.")

print("\nREADME saved:")
print(readme_path)
print("\nDone.")

print("\n[step01] Done. Review the tables above and the _audit folder.")
