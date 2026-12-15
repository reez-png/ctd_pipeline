"""What the pipeline can do, in one place: every step, what it needs, what it makes, and the decisions on record.

`tools/suncat_status.py <CRUISE>` reads this to say, for each step of a cruise, whether it is done, out of date,
ready to run, waiting for an input, or not applicable yet; the control panel (planned) reads the same list. Each
step names its inputs and outputs as a product key of `project_paths.PRODUCTS` with a file pattern, or as a path
under the cruise folder; `{CRUISE}` is replaced by the cruise id.

Status rules (`evaluate`):
- waiting: a required input has no file yet (for example no raw SUNA frames).
- not applicable yet: an input the step may lack by design is missing (bottle nitrate not back, no chlorophyll
  bottles, no `.btl` files); the step is skipped, not failed.
- ready: every input is there and no output yet.
- out of date: an input changed after the outputs were made. With a run record (suncat.run_record) this is
  judged by content: an input rewritten with the same bytes (Sea-Bird reruns rewrite every .cnv) is not a change.
  Without one it is judged by file times alone, and says so (basis "file times"): a copied or restored folder, or
  a rewrite with the same content, then shows as out of date when rerunning would change nothing.
- done: every output is there and nothing it reads has changed.
- held: a person held the step, with a reason (metadata/held_steps.csv); never offered as the next step.
"""
from __future__ import annotations

import csv
from datetime import datetime
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable

from suncat import run_record

# ---------------------------------------------------------------------------------------------------------------
# Describing files
# ---------------------------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Files:
    """A set of files: `product` is a key of project_paths.PRODUCTS (or None for a path under the cruise folder),
    `pattern` a glob relative to it. `label` is what a person reading the status sees."""
    product: str | None
    pattern: str
    label: str
    filled: str = ""                       # a CSV column that must hold a value in at least one row

    def resolve(self, cruise_id: str, cruise_dir: Path, product_dir: Callable[[str, str], Path]) -> list[Path]:
        base = product_dir(cruise_id, self.product) if self.product else cruise_dir
        pat = self.pattern.replace("{CRUISE}", cruise_id)
        if not base.is_dir():
            return []
        found = sorted(p for p in base.glob(pat) if p.is_file())
        if self.filled:
            found = [p for p in found if _column_has_value(p, self.filled)]
        return found


def _column_has_value(path: Path, column: str) -> bool:
    try:
        with path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                if str(row.get(column) or "").strip() not in ("", "nan", "NaN"):
                    return True
    except (OSError, csv.Error, UnicodeDecodeError):
        return False
    return False


def P(product: str, pattern: str, label: str) -> Files:
    return Files(product, pattern, label)


def C(pattern: str, label: str, filled: str = "") -> Files:
    return Files(None, pattern, label, filled)


# ---------------------------------------------------------------------------------------------------------------
# Steps
# ---------------------------------------------------------------------------------------------------------------

NOTEBOOKS = "processing_scripts/notebook"


@dataclass(frozen=True)
class Step:
    id: str
    title: str
    purpose: str                           # one or two plain sentences, for someone new to the pipeline
    runner: str                            # repo-relative path of the notebook or script
    how: str                               # "notebook", "script" (takes the cruise id) or "terminal" (run by hand)
    needs: tuple[Files, ...] = ()
    optional: tuple[Files, ...] = ()       # inputs the step may lack by design: missing means "not applicable yet"
    needs_one_of: tuple[Files, ...] = ()   # at least one of these (stations.csv or the cast summary)
    makes: tuple[Files, ...] = ()
    makes_any: bool = False                # True: one of `makes` is enough (stations.csv or the cast summary)
    group: str = ""
    decision: str = ""                     # the decision this step informs, if any (see DECISIONS)
    rerun_safe: bool = True                # False: run by a person from a terminal, never from the panel
    manual: str = ""                       # for those: how, in a sentence

    def command(self, cruise_id: str) -> str:
        if self.how == "notebook":
            return f"python tools\\run_notebook.py {self.runner} --set CRUISE_ID={cruise_id}"
        if self.how == "script":
            return f"python {self.runner} {cruise_id}"
        return f"python {self.runner} --cruise {cruise_id} --dry-run   (then --run)"


RAW_SUNA = P("suna_raw", "*.[cC][sS][vV]", "raw SUNA frames (L0/SUNA)")
CNV = P("ctd_datcnv", "*.cnv", "CTD .cnv files (L1/CTD)")
CTD_1S = P("ctd_1s", "*.cnv", "CTD 1 s files (L1/CTD/CTD_1s)")
SUNA_L1 = P("suna_l1", "*__L1.csv", "SUNA spectral QC tables (L1/SUNA)")
SUNA_1S = P("suna_l2", "*_SUNA_1s.csv", "merged SUNA on the CTD 1 s base (L2/SUNA)")
COLOCATED = P("suna_l2", "{CRUISE}__suna_L2_colocated.csv", "co-located SUNA frames (L2/SUNA)")
BOTTLE_NO3 = C("metadata/bottle_nitrate/{CRUISE}_bottle_nitrate.csv", "bottle nitrate table")
CALIBRATION = C("metadata/suna_calibration.json", "the stated SUNA calibration")
NITRATE = P("nitrate_qc", "*_nitrate_QC.csv", "production nitrate (L2/nitrate)")
CHLA = C("metadata/chla/*chl*.csv", "extracted chlorophyll bottles")
BIN_1M = P("ctd_grid_1m_down", "*.cnv", "Sea-Bird 1 dbar down-cast bins (L3/CTD/CTD_1m_down)")
READABLE = P("profile_tables", "*_readable.csv", "readable profile tables (L3/CTD/profiles_readable)")
STATIONS = C("metadata/stations.csv", "station positions (stations.csv, lat_deg filled)", filled="lat_deg")
CAST_SUMMARY = C("metadata/{CRUISE}_CTD_cast_summary.csv", "cast summary with positions", filled="latitude_start")

STEPS: tuple[Step, ...] = (
    Step("sbe", "Sea-Bird processing", "Converts the raw CTD files and runs the Sea-Bird chain (Filter, Align, "
         "Cell Thermal Mass, Section, Loop Edit, Derive, Bin Average), giving the cleaned casts and the 1 dbar bins.",
         f"{NOTEBOOKS}/step01_run_sbe_processing_v2.py", "terminal",
         needs=(P("ctd_raw", "*.hex", "raw CTD files (L0/CTD)"),),
         makes=(P("ctd_derived", "*.cnv", "derived casts (L1/CTD/Derived)"), CTD_1S, BIN_1M),
         group="CTD", rerun_safe=False,
         manual="Needs SBE Data Processing: run it from a terminal, dry run first, then --run."),
    Step("suna_inventory", "SUNA inventory", "Lists every raw SUNA file and checks the instrument's health "
         "(lamp, humidity, frame counts) before anything uses its data.",
         f"{NOTEBOOKS}/suna/step00_suna_inventory.ipynb", "notebook",
         needs=(RAW_SUNA,), makes=(C("_audit/suna/{CRUISE}__suna_inventory.csv", "SUNA inventory table"),),
         group="SUNA"),
    Step("suna_qc", "SUNA spectral QC", "Flags every SUNA frame that cannot be trusted: warm-up, saturation, weak "
         "signal, poor spectral fit, out of the water.",
         f"{NOTEBOOKS}/suna/step01_suna_spectral_qc.ipynb", "notebook",
         needs=(RAW_SUNA, CNV), makes=(SUNA_L1,), group="SUNA"),
    Step("merge", "CTD and SUNA merge", "Puts the SUNA frames on the CTD's 1 s time base by UTC time, using the "
         "SUNA clock offset on record. Which SUNA file belongs to which cast comes from suna_cast_map.csv, or from a "
         "map the step proposes by time overlap (saved for review).",
         f"{NOTEBOOKS}/step02_merge_ctd_suna.ipynb", "notebook",
         needs=(SUNA_L1, CTD_1S),
         makes=(SUNA_1S,), group="SUNA"),
    Step("colocation", "SUNA co-location", "Gives every SUNA frame a pressure, cast and leg (down or up), both as "
         "logged and clock-corrected.",
         f"{NOTEBOOKS}/suna/step02_suna_colocation.ipynb", "notebook",
         needs=(SUNA_L1, CNV), makes=(COLOCATED,), group="SUNA"),
    Step("time_lag", "SUNA clock check", "Measures how far the SUNA's clock is off the CTD's, from when each "
         "instrument sees the water. A wrong clock makes the profiles look lagged.",
         f"{NOTEBOOKS}/suna/step04_suna_time_lag.ipynb", "notebook",
         needs=(COLOCATED,), makes=(C("_audit/suna/time_lag/{CRUISE}__suna_time_lag_per_cast*.csv", "clock offset per cast"),),
         group="SUNA", decision="suna_time_offset"),
    Step("response", "SUNA response time", "Estimates how slowly the SUNA responds on each cast, from the "
         "difference between its down- and up-cast, and finds unusually slow casts.",
         f"{NOTEBOOKS}/suna/step02b_suna_response_correction.ipynb", "notebook",
         needs=(COLOCATED,), makes=(C("_audit/suna/{CRUISE}__suna_response_time.csv", "response time per cast"),),
         group="SUNA", decision="suna_slow_casts"),
    Step("bottle_cal", "SUNA bottle calibration", "Fits the SUNA against bottle nitrate where the water is "
         "homogeneous, so the sensor's lag cannot bias the fit.",
         f"{NOTEBOOKS}/suna/step03_suna_bottle_calibration.ipynb", "notebook",
         needs=(COLOCATED,), optional=(BOTTLE_NO3,), makes=(P("suna_calibrated", "*", "calibrated SUNA cross-check"),),
         group="Nitrate", decision="suna_calibration"),
    Step("nitrate_qc", "Nitrate QC (production)", "Applies the stated calibration and the Zheng et al. (2024) "
         "checks, giving the nitrate every later step uses.",
         f"{NOTEBOOKS}/step03_nitrate_qc.ipynb", "notebook",
         needs=(SUNA_1S, CALIBRATION), makes=(NITRATE,), group="Nitrate"),
    Step("lag_diagnosis", "SUNA lag diagnosis", "Summarises the clock, the kind of response (sensor time constant "
         "or flushing) and how the bottles match, in one table.",
         "tools/diagnose_suna_lag.py", "script",
         needs=(NITRATE,), makes=(C("_audit/suna/{CRUISE}__suna_lag_diagnosis.csv", "lag diagnosis table"),),
         group="Nitrate"),
    Step("chl_cal", "Chlorophyll calibration", "Calibrates the fluorometer against extracted chlorophyll bottles, "
         "leaving out daytime near-surface bottles affected by quenching.",
         f"{NOTEBOOKS}/productivity/step07_productivity_calibration.ipynb", "notebook",
         needs=(P("ctd_derived", "*.cnv", "derived casts"),), optional=(CHLA,),
         makes=(P("chl_calibrated", "*", "calibrated chlorophyll (L2/productivity)"),), group="Chlorophyll"),
    Step("chl_cal_noremoval", "Chlorophyll calibration, all bottles", "The same fit keeping the quenched bottles, "
         "for comparison.",
         f"{NOTEBOOKS}/productivity/step07_noremoval_productivity_calibration.ipynb", "notebook",
         needs=(P("ctd_derived", "*.cnv", "derived casts"),), optional=(CHLA,),
         makes=(P("chl_calibrated_noNPQ", "*", "calibrated chlorophyll, all bottles"),), group="Chlorophyll"),
    Step("npq_compare", "Quenching comparison", "Overlays the two chlorophyll calibrations to show what removing "
         "quenched bottles changes.",
         f"{NOTEBOOKS}/productivity/step07_npq_comparison.ipynb", "notebook",
         needs=(P("ctd_derived", "*.cnv", "derived casts"),), optional=(CHLA,),
         makes=(C("_audit/productivity_compare/{CRUISE}__npq_comparison_table.csv", "comparison table"),),
         group="Chlorophyll"),
    Step("stations", "Station positions", "Builds the table of each cast's start time and position, which the "
         "sections and the daylight rules need. Positions missing from the files are filled in by hand.",
         "tools/make_stations_table.py", "script",
         needs=(CNV,), makes=(C("metadata/stations.csv", "stations.csv"),
                              C("metadata/{CRUISE}_CTD_cast_summary.csv", "cast summary")),
         makes_any=True, group="Positions",
         decision="stations", rerun_safe=False,
         manual="stations.csv also holds positions filled in by hand. Run the tool from a terminal: without "
                "--write it only prints the table; compare that with stations.csv, and replace the file "
                "(--write --force) only after keeping the hand-filled positions."),
    Step("grid", "L3 gridding", "Puts the CTD, nitrate and chlorophyll on the same 1 dbar down-cast bins, with "
         "their flags.",
         f"{NOTEBOOKS}/step08_grid_l3.ipynb", "notebook",
         needs=(BIN_1M,), makes=(P("grid_1m_down", "*_L3_1m_down.csv", "gridded casts (L3/gridded)"),),
         group="Products"),
    Step("profiles", "Profile figures and tables", "Draws each cast's profiles and writes readable tables with "
         "plain column names.",
         f"{NOTEBOOKS}/step04_plot_profiles.ipynb", "notebook",
         needs=(BIN_1M,), makes=(READABLE,), group="Products"),
    Step("diagnostics", "Profile diagnostics", "Finds the thermocline, halocline, mixed layer, nitracline and "
         "deep chlorophyll maximum of each cast.",
         f"{NOTEBOOKS}/step05_profile_diagnostics.ipynb", "notebook",
         needs=(BIN_1M,), makes=(C("_audit/profile_diagnostics.csv", "diagnostics table"),), group="Products"),
    Step("sections", "Hydrographic sections", "Draws cross-shelf sections of the casts with positions.",
         f"{NOTEBOOKS}/step06_hydrographic_sections.ipynb", "notebook",
         needs=(BIN_1M,), needs_one_of=(STATIONS, CAST_SUMMARY),
         makes=(C("_audit/sections/{CRUISE}__section__*.csv", "section grids"),),
         group="Products"),
    Step("combine", "Combined cruise table", "Stacks the readable tables of every cast into one cruise table.",
         "combine_readable_profiles.py", "script",
         needs=(READABLE,), makes=(P("profiles_table", "combined_all_casts_*.csv", "combined cruise table"),),
         group="Products"),
    Step("pierre_export", "Bottle export (Pierre's template)", "Writes the bottle-fire data in the 26-column "
         "template, with notes on every blank or derived column.",
         "tools/export_btl_pierre.py", "script",
         needs=(), optional=(P("ctd_bottle", "*.btl", "bottle files (.btl)"),),
         makes=(P("ctd_bottle", "Pierre_CSV/{CRUISE}_bottles_pierre.csv", "Pierre export"),), group="Products"),
)

# ---------------------------------------------------------------------------------------------------------------
# Decisions on record: settings a person chose, written by a tool, read by the steps
# ---------------------------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Decision:
    id: str
    title: str
    file: str                              # under the cruise folder
    tool: str                              # what writes it
    meaning: str
    filled: str = ""                       # a CSV column whose filled rows are worth counting


DECISIONS: tuple[Decision, ...] = (
    Decision("suna_time_offset", "SUNA clock offset", "metadata/suna_time_offsets.csv",
             "tools/set_suna_time_offset.py", "Seconds added to the SUNA's time stamps so they match the CTD."),
    Decision("suna_slow_casts", "Slow SUNA casts", "metadata/suna_response.csv",
             "tools/set_suna_slow_casts.py", "Casts whose SUNA responded unusually slowly, flagged downstream."),
    Decision("suna_calibration", "SUNA calibration", "metadata/suna_calibration.json",
             "tools/set_suna_calibration.py", "The gain and offset applied to the nitrate: fitted from this "
             "cruise's bottles, or adopted with its source stated."),
    Decision("bad_bins", "Blanked bins", "metadata/ctd_bad_bins.csv",
             "by hand (template in cruises/_TEMPLATE/metadata)", "Bins blanked for a known instrument problem, "
             "with the reason."),
    Decision("stations", "Station positions", "metadata/stations.csv",
             "tools/make_stations_table.py, then by hand", "Each cast's position; casts without one are left out "
             "of the sections.", filled="lat_deg"),
)

# ---------------------------------------------------------------------------------------------------------------
# Status
# ---------------------------------------------------------------------------------------------------------------

DONE, STALE, READY, WAITING, NOT_YET, HELD = "done", "out of date", "ready", "waiting", "not applicable yet", "held"
CONTENTS, FILE_TIMES = "contents", "file times"


@dataclass
class StepStatus:
    step: Step
    state: str
    detail: str = ""
    outputs: list[Path] = field(default_factory=list)
    inputs: list[Path] = field(default_factory=list)
    basis: str = ""                        # for out of date: CONTENTS (run record) or FILE_TIMES (no record)
    record: str = ""                       # the run record entry, described, if there is one


def _newest(paths: Iterable[Path]) -> float:
    return max((p.stat().st_mtime for p in paths), default=0.0)


def _day(t: float) -> str:
    return datetime.fromtimestamp(t).strftime("%d %b %H:%M")


def step_inputs(step: Step, cruise_id: str, cruise_dir: Path, product_dir: Callable[[str, str], Path]) -> list[Path]:
    """Every input file a step reads, required, optional or either-of, as they are now."""
    files = step.needs + step.optional + step.needs_one_of
    return sorted({p for f in files for p in f.resolve(cruise_id, cruise_dir, product_dir)})


def evaluate(cruise_id: str, cruise_dir: Path, product_dir: Callable[[str, str], Path],
             steps: Iterable[Step] = STEPS) -> list[StepStatus]:
    """The status of every step for one cruise (rules in the module docstring)."""
    out: list[StepStatus] = []
    holds = run_record.held(cruise_dir)
    for s in steps:
        need = {f.label: f.resolve(cruise_id, cruise_dir, product_dir) for f in s.needs}
        opt = {f.label: f.resolve(cruise_id, cruise_dir, product_dir) for f in s.optional}
        made = {f.label: f.resolve(cruise_id, cruise_dir, product_dir) for f in s.makes}
        either = {f.label: f.resolve(cruise_id, cruise_dir, product_dir) for f in s.needs_one_of}
        missing = [k for k, v in need.items() if not v]
        if either and not any(either.values()):
            missing.append(" or ".join(either))
        need.update(either)
        lacking = [k for k, v in opt.items() if not v]
        outputs = [p for v in made.values() for p in v]
        inputs = sorted({p for v in list(need.values()) + list(opt.values()) for p in v})
        have_all = (any(made.values()) if s.makes_any else all(made.values())) if made else False
        st = StepStatus(s, DONE, "", outputs, inputs)
        if s.id in holds:
            reason, since, by = holds[s.id]
            st.state = HELD
            st.detail = f"held{' since ' + since if since else ''}{' by ' + by if by else ''}: {reason}"
        elif missing:
            st.state, st.detail = WAITING, "needs " + ", ".join(missing)
        elif lacking:
            st.state, st.detail = NOT_YET, "no " + ", ".join(lacking) + " yet"
        elif not have_all:
            st.state, st.detail = READY, "inputs present, not run yet"
        else:
            newest_in, newest_out = _newest(inputs), _newest(outputs)
            st.detail = f"{len(outputs)} output file(s)"
            comp = run_record.compare(cruise_dir, s.id, inputs)
            if comp:
                st.record = comp.describe()
            if newest_in > newest_out:
                if comp is None:
                    f = max(inputs, key=lambda p: p.stat().st_mtime)
                    st.state, st.basis = STALE, FILE_TIMES
                    st.detail = (f"{f.name} ({_day(newest_in)}) is newer than its outputs ({_day(newest_out)}); "
                                 f"file times only, no run record")
                elif comp.changed:
                    more = f" and {len(comp.changed) - 1} more" if len(comp.changed) > 1 else ""
                    st.state, st.basis = STALE, CONTENTS
                    st.detail = f"{Path(comp.changed[0]).name}{more} changed since {comp.describe()}"
                else:
                    st.detail += f"; inputs rewritten since, contents unchanged ({comp.describe()})"
        out.append(st)
    return out


LABELS = {DONE: "done", STALE: "OUT OF DATE", READY: "ready", WAITING: "waiting", NOT_YET: "not yet", HELD: "held"}


def label(st: StepStatus) -> str:
    """The short state shown to people: out of date judged by file times alone is marked with a question."""
    return "out of date?" if st.state == STALE and st.basis == FILE_TIMES else LABELS[st.state]


def next_step(statuses: list[StepStatus]) -> StepStatus | None:
    """The first step, in pipeline order, that is ready or whose inputs changed; failing that, the first one out of
    date by file times only. Held steps are never offered."""
    for st in statuses:
        if st.state == READY or (st.state == STALE and st.basis == CONTENTS):
            return st
    for st in statuses:
        if st.state == STALE:
            return st
    return None
