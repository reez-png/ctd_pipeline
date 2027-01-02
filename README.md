# SUNCAT: SUNA and CTD Analysis Toolkit

![tests](https://github.com/reez-png/ctd_pipeline/actions/workflows/tests.yml/badge.svg)

**SUNCAT** is the cruise-centric processing of Sea-Bird CTD casts and a rosette-mounted SUNA nitrate sensor for
the Ocean Margins Initiative (OMI) on the Ghana shelf. It follows the June 2026 OMI specification (Marrec, Lucas),
the SUNA quality control of Zheng et al. (2024), and a data-level scheme agreed in November 2026: calibrate and
flag at native resolution (L2), then grid once (L3).

The repository holds two things:

- **`suncat`**, an installable Python package (`src/suncat/`) with the tested core: readers, sectioning, seawater
  functions, SUNA spectral QC, bottle pairing, response and calibration fits, gridding, and an optional
  Windows-only backend that drives SBE Data Processing.
- **The cruise notebooks and scripts** (`processing_scripts/notebook/`, `tools/`) that use it to turn raw
  instrument files into calibrated, flagged products, organised by cruise under L0 to L3.

Built on, and checked against, three cruises: P45_06 (April 2026, 11 casts), P45_07 (July and August 2026, 31
casts) and P45_08 (December 2026, 10 casts). On 1 Jan 2027 each was rebuilt from its raw files with the tuned
temperature alignment and Cell Thermal Mass, and matched a sandbox rebuild from a fresh copy of the same code file
for file (P45_08 up to the inputs it still lacks: bottle nitrate, chlorophyll bottles, station positions). What the pipeline recovers on them, and what it cannot yet settle, is in
[`docs/VALIDATION.md`](docs/VALIDATION.md).

Contents: [instruments](#1-the-instruments-it-is-built-for) ·
[install](#2-install) · [data levels](#3-data-levels-and-layout) · [running a cruise](#4-running-a-cruise) ·
[the steps](#5-the-steps) · [results and findings](#6-results-and-findings) ·
[other instruments](#7-adapting-it-to-another-ctd-or-sensor-suite) · [tools](#8-helper-tools) ·
[tests](#9-tests-baseline-and-ci) · [known gaps](#10-known-gaps-and-planned-work) · [references](#references)

---

## 1. The instruments it is built for

One instrument suite, the same on P45_06, P45_07 and P45_08, under one configuration file (`19-8460.xmlcon`):

| Instrument | Serial | Calibration | Reaches the pipeline as |
|---|---|---|---|
| Sea-Bird SBE 19plus V2 SeaCAT, profiling mode, 4 Hz, strain-gauge pressure | 8460 | temperature and conductivity 3 Aug 2025; pressure 4 Sep 2025 | `tv290C`, `c0S/m`, `prdM` |
| Sea-Bird SBE 43 dissolved oxygen | 4704 | 8 Jul 2025 | `sbeox0V`, `sbeox0Mm/L`, `sbox0Mm/Kg` |
| Satlantic log PAR | 2419 | 28 Jul 2025 | `par/sat/log` |
| WET Labs C-Star transmissometer, 25 cm path | 2655 | 10 Sep 2025 | `CStarAt0` |
| Sea-Bird ECO V2 (chlorophyll at 470 and 435 nm excitation, backscatter at 700 nm), on the CTD's RS-232 port | 10043 | characterization 8 Sep 2025 | `flECO-AFL` (470 nm chlorophyll); `flECO-AFL1` (most likely 435 nm, not used); backscatter not exported |
| Sea-Bird SUNA V2 nitrate, open path, own logger and clock | 2503 | `SNA2503C.cal`; saltwater verification 20 Aug 2025 | raw SATSLF frames (`.CSV`), merged by time |
| Sea-Bird SBE 55 ECO water sampler (Niskins) | not in the `.xmlcon` | | `.afm` auto-fire log per cast (P45_07 and P45_08) |

Two facts about this suite shape the processing (details in
[`docs/PROCESSING_PARAMETERS.md`](docs/PROCESSING_PARAMETERS.md)):

- **The ECO V2 sent Legacy (ECO Classic) counts**, which saturate at 4130, while the `.xmlcon` holds the
  characterization sheet's coefficients rather than the Legacy ones the sensor's `GetCC` reports. The bottle
  calibration in step07 absorbs the difference; the `.cnv` fluorescence itself cannot be read as the factory scale.
- **The SUNA logs on its own clock** and responds with a lag. On P45_07 its clock stamped 16 s late (water entry,
  27 casts); with that corrected, its response time is a median 5.9 s over 31 casts, much slower on four. Its frames
  are matched to the CTD by UTC time, the clock offset is measured and corrected first, and the response is assessed
  per cast before any bottle calibration.

---

## 2. Install

```bash
git clone https://github.com/reez-png/ctd_pipeline.git
cd ctd_pipeline
python -m venv .venv
.venv\Scripts\activate           # Windows (macOS/Linux: source .venv/bin/activate)
pip install -r requirements.txt
pip install -e ".[dev]"          # the suncat package (editable) and pytest
pytest -q
```

Developed on Python 3.14; CI runs the tests on 3.10 to 3.12. `requirements.txt` gives minimum versions,
`requirements-lock.txt` the exact tested environment. The notebook kernel must be the environment `suncat` is
installed in. step01 also needs Sea-Bird **SBE Data Processing** (Windows); everything after it is pure Python.

**Working in JupyterLab.** `.\Start-SUNCAT.ps1` (right-click, Run with PowerShell) opens JupyterLab in the repository
with the project's environment, after checking what it needs. Once per computer:

```powershell
.venv\Scripts\python.exe -m pip install -e ".[lab]"     # JupyterLab, widgets, nbstripout
.venv\Scripts\python.exe -m nbstripout --install        # strip notebook outputs before git sees them
.venv\Scripts\python.exe tools\data_guard.py --install-hook   # refuse commits that carry data or secrets
```

The last two lines matter: a saved notebook keeps its outputs, which can hold cruise data, and this repository is
public. `.gitattributes` already names the filter; each computer must register it. The data guard
(`tools/data_guard.py`) then checks every commit before it is made: data and instrument files outside a short list of
allowed paths, anything else in a real cruise folder, notebooks with outputs, files over 2 MB, and token-shaped
text. GitHub runs the same check on every push (`.github/workflows/data-guard.yml`). By then the files are already
on GitHub, and the check blocks a merge only if main's branch protection requires it, so the hook on each computer
is the real protection. Anything pushed, even to a branch deleted afterwards, counts as published (anyone may have
fetched it, and a pull request keeps its commits on GitHub); a pushed token must be revoked where it was issued. The guard is best effort:
it knows a list of file types and key shapes, and a table saved as `.txt` or `.json` outside the cruise folders
passes.

**Control panel.** `processing_scripts/notebook/SUNCAT_control_panel.ipynb` (opened by `Start-SUNCAT.ps1`) is
one page with three views over the same steps and status rules as `tools/suncat_status.py`:
**Results** (where each cruise stands, decisions on record, products, figures), **Run** (run a step that is safe to
rerun: it says what it will rewrite and asks first, copies the outputs it replaces to the cruise's `_audit/panel_before`,
keeps the newest three copies per step, and compares old and new outputs afterwards; hold, release or mark current
with a reason) and **Learn** (what every step reads and writes, and what each decision means). It never runs
Sea-Bird processing and never changes a calibration or other decision: those stay with their own tools and the person
responsible. A lock file stops two panels running steps on one cruise at the same time. Each run's log and result
(which files changed, and which cells of each changed table, before and after) are saved beside the copy as
`_panel_run.log` and `_panel_result.txt`, and the Run view shows the last run of each step. A run that writes none
of its outputs (a dry run) is not recorded as a run. `tools/compare_table.py BEFORE AFTER` (or `--panel CRUISE STEP`)
gives the same cell-by-cell comparison from a terminal.

**Try it without cruise data.** `cruises/_EXAMPLE` (three synthetic casts) runs the whole path after step01, from
the SUNA QA to step08 and the figures, and recovers what was planted in it; the order and the expected numbers are
in [`cruises/_EXAMPLE/README_EXAMPLE.md`](cruises/_EXAMPLE/README_EXAMPLE.md), and `tests/test_example_cruise.py`
checks them. `tools/make_synthetic_cruise.py <root>` writes cruises built to differ from P45 (another hemisphere,
other column names, cast numbering). The calibration files must be reachable: either run from the repo, or copy
`metadata/calibration/` next to `cruises/` under your data root.

```bash
python tools/run_notebook.py processing_scripts/notebook/suna/step01_suna_spectral_qc.ipynb --set CRUISE_ID=_EXAMPLE
```

To keep data outside the repository, point the notebooks and scripts at a data root holding `cruises/` with the
environment variable `CTD_PIPELINE_ROOT` (`suncat.config` and `tools/make_baseline.py` read `SUNCAT_CTD_ROOT`).

**Data availability.** This repository holds the processing code only. The cruise measurements (raw `.hex`, SUNA
frames, L0 to L3 products, discrete nutrient, chlorophyll and oxygen tables, station positions) are excluded by
`.gitignore`; they are part of the OMI P45 cruise dataset and available on reasonable request. `tools/export_dataset.py`
writes a cruise's profiles in the form a data repository expects ([`docs/DATA_EXPORT.md`](docs/DATA_EXPORT.md)). The Sea-Bird PSA
files are tracked (`psa/`), and [`docs/PROCESSING_PARAMETERS.md`](docs/PROCESSING_PARAMETERS.md) records every
processing parameter with the reason for it.

---

## 3. Data levels and layout

| Level | Meaning | Resolution |
|---|---|---|
| **L0** | raw, as logged: CTD `.hex` (and `.afm`), SUNA frames | instrument |
| **L1** | cleaned per cast: SBE stages DatCnv to Derive, the CTD 1 s time base, SUNA spectral-QC tables | native |
| **L2** | merged, calibrated and flagged: CTD and SUNA on one time base, nitrate on the bottle scale, chlorophyll calibrated, flags carried, down and up legs identified | native |
| **L3** | gridded: one table per cast on the SBE 1 dbar down-cast bins, plus the SBE bin files and readable tables | 1 dbar |

Every folder is defined once, in `project_paths.py` (`PRODUCTS`, `product_dir()`), and pinned by
`tests/test_layout.py`. The full map, and how a cruise was moved from the old layout, is in
[`docs/DATA_LEVELS.md`](docs/DATA_LEVELS.md). Never build `L1`/`L2`/`L3` paths by hand in a step.

```text
cruises/<CRUISE_ID>/
├── L0/CTD/                    *.hex (+ *.afm beside each, same name)
├── L0/SUNA/                   raw SUNA frames
├── L1/CTD/                    DatCnv *.cnv; Filter/ Align_CTD/ Cell_tm/ Section/ Loop_Edit/ Derived/ CTD_1s/
├── L1/SUNA/                   per-frame spectral QC (suna_L1_clean)
├── L2/SUNA/                   <cast>_SUNA_1s.csv (merged), <CRUISE>__suna_L2_colocated.csv
├── L2/SUNA_calibrated/        step03_suna_bottle_calibration's corrected profiles (a cross-check, not plotted)
├── L2/nitrate/                <cast>_nitrate_QC.csv: the production nitrate (step03_nitrate_qc)
├── L2/productivity/           calibrated chlorophyll, every scan (step07); productivity_noNPQ/ beside it
├── L2/CTD/Bottle/             .btl (bottle mode)
├── L3/CTD/CTD_1m_down/        SBE Bin Average, 1 dbar down-cast
├── L3/CTD/profiles_readable/  <cast>_readable.csv (step04); combined_all_casts_*.csv in L3/CTD/
├── L3/gridded/                <cast>_L3_1m_down.csv: CTD, nitrate and chlorophyll with their flags (step08)
├── metadata/                  per-cruise settings and discrete samples (below)
├── _audit/                    logs, QC tables, fit tables
└── _figures/                  qc/ and profiles/ (figures are not data)
```

All of `L0` to `L3`, `_audit` and `_figures` are git-ignored. Of `metadata/`, only `suna_cast_map.csv` and the
`*_TEMPLATE.csv` files are tracked. `metadata/ctd_bad_bins.csv` (optional, local like the rest) lists bins to blank for a known instrument
problem, such as bottom contact: cast, pressure range, variables (`all` or name patterns) and the reason. step08,
step04, step05 and step06 blank those bins where they read the 1 dbar files and write the reason beside them
(`bad_bin_reason`, `Bad_bin_reason` in the readable tables); the Sea-Bird `.cnv` files are left as recorded.
Template: `cruises/_TEMPLATE/metadata/ctd_bad_bins_TEMPLATE.csv`.

---

## 4. Running a cruise

Copy `cruises/_TEMPLATE/` to `cruises/<CRUISE_ID>/`, put the raw files in `L0/CTD` and `L0/SUNA` (see
[`docs/CRUISE_DATA_COLLECTION.md`](docs/CRUISE_DATA_COLLECTION.md)), and run the steps in this order. Notebooks can
be run from Jupyter or the command line:

```bash
python tools/run_notebook.py processing_scripts/notebook/step08_grid_l3.ipynb --set CRUISE_ID=P45_07
```

`python tools/suncat_status.py <CRUISE>` shows where a cruise stands: each step done, out of date, ready, waiting
for an input, or not applicable yet, the decisions on record, and the next step to run (`--list` describes every
step). The steps are defined once, in `suncat.catalog`.

"Out of date" is judged by content where it can be. Every step run through `tools/run_notebook.py` records what
its inputs were (size, time and SHA-256, in the cruise's git-ignored `_audit/run_record.json`), so a Sea-Bird rerun
that rewrites the `.cnv` files with the same bytes no longer marks everything downstream. A step with no record yet
is judged by file times alone and shown as `out of date?`. Two decisions are written with a reason that stays on
show: `--hold STEP --reason "..."` (left until an input arrives; never offered as next, `--release` undoes it) and
`--mark-current STEP --reason "..."` (outputs known to match their inputs, for example after a sandbox reprocess
reproduced them). Changes to the code are not tracked: a step whose notebook changed is not called out of date.

| # | Step | Writes | Then |
|---|---|---|---|
| 1 | `step01_run_sbe_processing_v2.py` (PyCharm; dry run first) | L1/CTD stages, L3/CTD/CTD_1m_down, L2/CTD/Bottle | |
| 2 | `suna/step00_suna_inventory`, `suna/step01_suna_spectral_qc` | L1/SUNA flags | |
| 3 | `step02_merge_ctd_suna`, `suna/step02_suna_colocation` | L2/SUNA | |
| 4 | `suna/step04_suna_time_lag` | the clock offset (water entry), with its interval | if the SUNA clock is off: `tools/set_suna_time_offset.py`, then rerun row 3 (both notebooks) before anything below |
| 5 | `suna/step02b_suna_response_correction` | response time per cast (needs no calibration), bottle test | `tools/set_suna_slow_casts.py` |
| 5b | `suna/step02c_cruise_hysteresis_comparison` | down/up mismatch as logged against clock-corrected, per cruise | |
| 6 | `build_bottle_nitrate_table.py` (with `.btl`) or `build_bottle_table.py` (without) | `metadata/bottle_nitrate/` | |
| 7 | `suna/step03_suna_bottle_calibration` | homogeneous-layer fit, L2/SUNA_calibrated | `tools/set_suna_calibration.py` (`fit` or `adopted`); bottles not back yet: `adopted --a1 1 --a0 0 --source "PROVISIONAL: onboard values, no bottles"` |
| 8 | `step03_nitrate_qc` | L2/nitrate (without bottles only under an `adopted` calibration) | |
| 8b | `tools/diagnose_suna_lag.py <CRUISE>` | the response's kind (time or flushing), start transient, bottle depth offset | reads L2/nitrate, so after row 8 |
| 9 | `productivity/step07_productivity_calibration` (and `_noremoval`, `_npq_comparison`) | L2/productivity | |
| 10 | `tools/make_stations_table.py <CRUISE> --write` | `metadata/stations.csv` | |
| 11 | `step08_grid_l3` | L3/gridded | |
| 12 | `step04_plot_profiles`, `step05_profile_diagnostics`, `step06_hydrographic_sections`; `combine_readable_profiles.py` | figures, readable tables | |

Per-cruise settings live in `cruises/<CRUISE_ID>/metadata/`, written by the tools rather than edited by hand, so a
run command or a notebook default cannot change them silently:

| File | Says | Written by | Read by |
|---|---|---|---|
| `suna_cast_map.csv` | which SUNA file belongs to which cast | you (or step02's proposal) | step02, step03 |
| `suna_time_offsets.csv` | the SUNA clock offset, per cast | `tools/set_suna_time_offset.py` | step02 |
| `suna_response.csv` | casts with a slow SUNA response | `tools/set_suna_slow_casts.py` | step02b, step06, step08 |
| `suna_calibration.json` | the Stage 3 calibration: `fit` from this cruise's bottles, or `adopted` with its source | `tools/set_suna_calibration.py` | step03 (required) |
| `stations.csv` (or `<CRUISE>_CTD_cast_summary.csv`) | each cast's start time and position | `tools/make_stations_table.py` | step06, step07, step08 (solar time), `tools/export_btl_pierre.py` |
| `ctd_bad_bins.csv` (optional) | bins to blank for a known instrument problem, with the reason (section 3) | you | step04, step05, step06, step08 |
| `bottle_nitrate/`, `chla/`, `winkler_oxygen/` | discrete samples (templates show the columns) | you, the bottle builders | step02b, step03, step07 |

**Before the first run**

- [ ] The PSAs in `psa/` (tracked in git, so a settings change is a commit that a sandbox reprocess can test): `01_datcnv`, `05_filter`, `02_alignctd`, `04_celltm`,
      `06a_loopedit_percentmean` (and `06b`), `07_derive`, `08b_binavg_1m_down`, `08d_binavg_1s_full`. step01 blanks
      their input and output directories, output file and name append in its working copies (`01_psa_sanitize_log.csv`),
      so a PSA saved after a test run in the GUI cannot rename the outputs. The bottle PSA is generated.
- [ ] `19-8460.xmlcon` and `SNA2503C.cal` in `metadata/calibration/` (or the cruise's `Instrument_Calibration_Files/`).
- [ ] For bottle mode, each `.afm` beside its `.hex` with the same name, and `APPLY_BOTTLES` set for the cruise.
- [ ] `suna_cast_map.csv` filled, and the bottle and chlorophyll tables in the template's columns.
- [ ] step01 dry run first; the same `CRUISE_ID` in every step. From a terminal, `python processing_scripts\notebook\step01_run_sbe_processing_v2.py --cruise P45_06 --dry-run` does the same without editing the file.

---

## 5. The steps

### step01: Sea-Bird processing (L0 to L1, and the 1 dbar bins at L3)

```text
DatCnv -> Filter -> Align CTD -> Cell Thermal Mass -> Section (Python) -> Loop Edit -> Derive -> Bin Average
```

- **Filter** (before Align): pressure 1.0 s; temperature and conductivity 0.5 s.
- **Align CTD**: temperature +0.575 s, conductivity 0 s, SBE 43 oxygen +5 s (provisional until Winkler data).
- **Cell Thermal Mass**: alpha 0.015, 1/beta 9.0.
- The temperature advance and the thermal-mass correction were tuned together in Dec 2026 on down-cast against
  up-cast salinity in the thermocline (52 casts of P45_06 to P45_08; `docs/VALIDATION.md`, "CTD temperature
  alignment and Cell Thermal Mass"). Sea-Bird's typical values (0.5 s with 0.03 / 7, or 0.04 / 8) left the
  down-cast 0.03 to 0.05 PSU fresher than the up-cast there; the tuned values leave 0.0005. `tools/ctm_scan.py`
  repeats the tuning for a new cruise, and `tools/ctm_downup.py` and `tools/ctm_effect.py` check a sandbox
  reprocess against the products. Decided by Reez on 31 Dec 2026; Drew and Pierre to review.
- **Section**, a Python step: removes the surface soak and the equilibration dip before Loop Edit, whose
  running-maximum-pressure rule the dip would otherwise poison. Since Dec 2026 it starts at the final descent from
  near the surface (`suncat.section.final_descent_start`): walking back from the deepest scan, pauses, a bottom
  stall, heave and mid-water loops do not stop it; only the soak or dip before the package came back near the
  surface does. The rule it replaces stopped at the first pause, or fell back to the 8 dbar crossing after a
  bottom stall. After a step01 rerun, `tools/compare_products.py` checks what moved and
  `tools/near_surface_legs_check.py` whether the regained depths agree down against up as well as deeper ones.
  The shallow-cast floor (Leah, Oct 2026) now only reports a cast under 35 dbar whose start is deeper
  than 5 dbar: it used to start at the record's first 5 dbar crossing, which on casts with a soak lies before the
  soak (P45_07 casts 24 to 26). `tools/section_onset_dryrun.py <CRUISE> [--plot]` prints both starts for every cast,
  reading only.
- **Loop Edit**: percent of mean speed (3 s window, 20%), minimum velocity 0.10 m/s.
- **Bin Average**: 1 dbar pressure bins, down-cast only (science), and 1 s bins over the full cast (SUNA merge).

Run it with `RUN_SBE_COMMANDS = False` first, check `_audit/01_psa_diagnostic.csv` (every PSA's `warnings` empty),
then set it `True`. Each module has a timeout, and the work folder copes with read-only and locked files.
**Bottle mode** (`APPLY_BOTTLES = True`, for casts with an `.afm`): Data Conversion writes `.cnv` and `.ros`,
Bottle Summary writes `.btl`; a cast without an `.afm` falls back to the profile PSA. P45_06 has no `.afm` (its
Niskins were fired on the move), so its bottle depths are the sample sheet's targets.

Lessons from the build, so they are not reintroduced: Section must come before Loop Edit (the order is not
interchangeable); the Section writer keeps the `.cnv` CRLF line endings byte for byte (LF-only makes SBE report
"Header line length exceeds buffer length"); "Create both data and bottle file" is `CreateFile=2` in the PSA
(`1` writes only the `.ros`); PSAs re-saved from the SBE GUI regain hardcoded output paths, so blank them again.

### The SUNA path

- **step00 / step01 (SUNA QA).** Frame inventory and instrument health; then per-frame spectral QC: warm-up,
  saturation, low signal, fit RMSE, humidity, an out-of-water gate built from each cast's own in-water frames, and
  surface breaks (the package back above 0.5 dbar for 30 s or more inside the CTD's wet interval). Writes the
  per-frame `suna_L1_clean` flag.
- **step02 (merge) and step02_suna_colocation.** SUNA frames onto the CTD 1 s time base by UTC, with the clock
  offset from `suna_time_offsets.csv`, refusing to interpolate across gaps; the co-located product gives every
  frame a pressure, a cast and a leg twice: as logged (`pressure_db`, `leg`, for step04's raw lag) and clock-corrected
  (`pressure_db_clock`, `leg_clock`). Every analysis of the profiles reads the corrected set
  (`suncat.nitrate.colocation.clock_view`), so a clock error cannot pass for sensor behaviour.
- **step04_suna_time_lag.** The SUNA-to-CTD lag by three methods, with confidence intervals, a drift test, and an
  independent check from water entry and exit. The CTD's times are the SBE 19plus's own clock, not the PC's
  or GPS's, so a SUNA set from the PC can still be seconds off (P45_08: 6.5 s).
- **step02b.** The SUNA's response time per cast from the disagreement between down- and up-cast (no bottles),
  then whether lag-corrected profiles match the bottles well enough to calibrate from them.
- **step02c and tools/diagnose_suna_lag.py.** How much of the down/up mismatch the clock explains (as logged against
  clock-corrected, paired by cast), what is left as an equivalent delay against step02b's tau, and whether that
  residual behaves like a time constant (the sensor) or like flushing per metre travelled (what remounting the SUNA
  could change). All cruises so far used one mounting, so the orientations themselves are not compared.
- **step03_suna_bottle_calibration.** The homogeneous-layer fit: only bottles where the down- and up-cast agree
  within 2 uM (at least 3 clean frames on each leg), with leave-one-out, so the lag cannot enter the gain.
- **step03_nitrate_qc** (production). Zheng et al. (2024): Stage 1 the onboard nitrate (the TSP re-derivation
  is work in progress), Stage 3 the calibration stated in `suna_calibration.json`, Stage 4 the assessment against
  bottles. Writes `L2/nitrate/<cast>_nitrate_QC.csv`, which step08 grids.

### step07: chlorophyll (and, when Winkler data exist, oxygen)

Fits `.cnv value = offset + gain x extracted chl-a` through bottles matched by depth (median of 1 m cells within
2 m on the down-cast), and applies it to every scan. Near-surface daytime bottles (10 m or shallower, 07 to 17
local solar time) are left out for quenching; the fit under a PAR rule (PAR at least 100 umol photons m-2 s-1 at
the bottle) is printed beside it. Each scan carries `chl_above_cal` where the value exceeds the highest bottle in
the fit. A fluorometer stuck at one value is treated as dead for that cast. `step07_noremoval` keeps the
quenched points; `step07_npq_comparison` overlays both. The oxygen path is coded and dormant.

### step08: L3 gridding

One table per cast on the SBE 1 dbar down-cast bins: the CTD's own bin averages unchanged, and the production
nitrate and calibrated chlorophyll averaged onto the same bins from flagged-clean samples. Per bin it adds:
- `nitrate_updown_uM` and `nitrate_hyst_flag`: down- and up-cast nitrate read at the bin centre from their own frames
  (within 2.5 dbar, 3 frames a leg), flagged where they differ by more than 2 uM;
- `chl_npq_risk` (daylight rule) and `chl_npq_risk_par` (PAR rule);
- `chl_above_cal`;
- the cast's SUNA response, with a per-cast summary in `_audit/gridding/`.

### step04 to step06: figures and tables

step04 profile figures and readable tables, with the nitrate and calibrated chlorophyll from step08's grid; step05 cline, DCM and mixed-layer diagnostics (no DCM where the fluorometer recorded nothing, with the reason in `dcm_note`); step06 cross-shelf
sections, with step08's nitrate and red ticks where the down/up check flags a bin.

### The CTD QC layer (step00a to step00e)

Diagnostics beside the chain that never change production data: Filter effect (step00a), Filter and Loop Edit
flag maps (step00b), Align advance sweeps (step00c), a stage-by-stage change audit that reproduces step01 to 0.0
difference (step00d), and soak against no-soak near-surface quality (step00e, `soak_quality_analysis`).

---

## 6. Results and findings

| | P45_06 | P45_07 | P45_08 |
|---|---|---|---|
| SUNA Stage 3 (`N_QC = (N - a0) / a1`) | adopted (11 Dec 2026): a1 0.880, a0 -0.50, `step03_nitrate_qc`'s all-bottle fit to 26 of 27 bottles (0.886, -0.59 before) | adopted (Dec 2026): a1 0.880, a0 -0.04 (the homogeneous-layer fit below) | bottles not back; onboard values stated as provisional |
| Chlorophyll (`.cnv value = offset + gain x chl-a`) | gain 1.123, offset -0.002, R2 0.67, n 15 | gain 0.515, offset +0.189, R2 0.95, n 18 | not yet |
| SUNA clock offset (added to SUNA time) | -5 s (assumed) | -16 s (water entry) | -6.5 s (water entry; see below) |
| SUNA homogeneous-layer fit on clock-corrected depths (Dec 2026) | a1 0.854, a0 -0.65, R2 0.966, 14 bottles (as logged: 0.862, -0.52, 13) | a1 0.880 (95% CI 0.821 to 0.939), a0 -0.04, R2 0.978, 24 bottles (as logged: 6) | |
| SUNA response time tau, median over casts (step02b, clock-corrected) | 7.2 s (90% interval 2.6 to 10.4) | 5.9 s (4.5 to 8.7) | 4.9 s (1.5 to 7.4) over 10 casts; 6.5 s on the 6 with a nitracline |
| 2 dbar bins with down and up more than 2 uM apart, as logged to clock-corrected (step02c, onboard scale) | 36% to 21% | 69% to 36% | 32% to 18% |
| Gridded 1 dbar bins with down and up more than 2 uM apart (step08, calibrated) | 30% | 42% (41.5% under the old 0.89 gain: those frames already carried the clock) | gridded since 1 Jan 2027 on the provisional onboard values; share not yet tallied |

The rows from the clock offset down come from the runs before the 11 Dec 2026 reprocess (new Section start, full
1 s record). The P45_07 response and bottle-depth results below were rechecked on it.

What the cruises showed, each with its evidence in [`docs/VALIDATION.md`](docs/VALIDATION.md):

- **Most of P45_07's down/up mismatch was the SUNA clock, not the sensor** (Dec 2026, clock-first rerun). With the
  16 s clock error corrected, |down - up| at the 49 bottle depths with both legs fell from a median 9.16 to 1.52 uM
  (smaller at 48 of 49; sign test p < 1e-12), and the bottles passing the homogeneous-water test rose from 6 to 24
  (13 above 2 uM). Across whole profiles (step02c) the share of 2 dbar bins with the legs more than 2 uM apart fell
  from 69% to 36%, and the casts' median mismatch in stratified bins from 10.5 to 4.7 uM, lower on 26 of 28 casts (exact
  sign test p = 3e-6). P45_06, with a smaller and only assumed offset (-5 s), moves the same way: 36% to 21% of
  bins, lower on 7 of 8 casts (p = 0.07), and |down - up| at its bottles 1.04 to 0.72 uM (smaller at 18 of 23,
  larger at 4; sign test p = 0.004). P45_08 (-6.5 s): 32% to 18%, lower on 5 of 5 casts (p = 0.06). The earlier reading of the mismatch as water held in the vertically mounted SUNA's optical path
  rested on uncorrected times and is withdrawn.
- **What remains is a short response, slow on a few casts.** After the clock, a first-order response with a median
  tau of 5.9 s (IQR 3.0 to 9.7 s, 31 casts) removes 84% of the down/up misfit (step02b; P45_06: 7.2 s, 74%; P45_08: 6.5 s on its 6 casts with a nitracline, none slow). Four P45_07 casts are slow (01, 09,
  10, 14: 20 to 47 s); slow casts went with deep casts and long time out of the water before the cast (Spearman rho
  +0.60 with idle time, p = 0.001, 29 casts; +0.48 with depth held fixed, p = 0.010; 11 Dec 2026 reprocess), and the slowness lasts through the cast, so it is not a
  transient at immersion. Observational: the cause is not identified. A 6 s response is enough to keep a third of
  the bins flagged: at 0.5 m/s each leg trails by about 3 m, so in a nitracline of 1 uM per metre the legs sit
  several uM apart. The gridded nitrate is the down-cast.
- **Whether remounting the SUNA would help is not answered by these data.** A flushing response (water replaced per
  metre travelled, what remounting could change) shortens with lowering speed; a sensor's own time constant does not.
  P45_07's casts were lowered at 0.41 to 0.66 m/s, and without its five casts with tau above twice the median at
  0.51 to 0.66 m/s; over that range the test cannot tell the two apart (slope of log tau on log speed -3.56, 95% CI
  -7.81 to +0.68, 25 casts, where 0 is a time constant and -1 flushing; with the slow casts -4.75, -6.85 to -2.64,
  steeper than either model, which is their depth and idle time riding on speed; 11 Dec 2026 reprocess; P45_06,
  0.35 to 0.57 m/s: -1.9, -8.7 to +4.8, before it; P45_08, 0.48 to 0.62 m/s: -7.3, -15.8 to +1.3, 7 casts). All cruises so far used the same
  mounting. What the clock-first rerun does show is that the case for remounting, the 16 uM up/down split, was
  mostly the clock. A direct test needs casts lowered at
  clearly different speeds at one station, or with the other orientation.
- **The bottles match water about 2 m shallower than their recorded depth** (P45_07, lag- and clock-corrected
  profiles, best offset -2.0 m, 90% interval over casts -2.5 to -1.0 m, 50 bottles on 21 casts, 11 Dec 2026
  reprocess; -1.5 m, -2.0 to -0.5, 42 bottles before it). The offset was chosen on these bottles, so its fit is
  optimistic; P45_08's bottles are the independent test. The SUNA clock left after its correction, -0.2 s (water-entry
  interval -1.0 to +2.2 s), is worth at most about 1.3 m at these speeds, so the clock alone does not account for it. Consistent with the Niskins
  sitting above the CTD's pressure sensor; to be measured on the rosette.
- **Three casts surfaced mid-cast** (151 to 202 s above 0.5 dbar; P45_07 casts 14 and 20, P45_06 cast 07), two of
  them among the slow casts (P45_07 14, P45_06 07): an observation, not yet a cause.
- **Until Dec 2026, Section cut the top of many down-casts.** Its start stopped at the first pause in the descent
  or, after a stall at the bottom, fell back to the 8 dbar crossing: 9 of P45_06's 11 casts, 14 of P45_07's 31 and
  4 of P45_08's 10 started at about 8 dbar, P45_07 cast 06 at 114.7 of 130.5 dbar and P45_08 cast 01 at 72.8 of
  88.7, and the shallow casts P45_07 24 to 26 from the first 5 dbar crossing, before their soak. Everything built on Section (Loop Edit, Derive, the 1 s and 1 m down-cast files, step07's chlorophyll
  matches, step08's grid, the figures) lacked those depths until all three cruises were rerun with the new rule
  on 11 Dec 2026; the regained depths agree down against up about as well as the water below them
  (`docs/VALIDATION.md`). P45_07's three
  near-surface bottles with no SUNA frame within 2 m (casts 02, 07 and 23) are on casts that start at 8 dbar. The
  SUNA timing and calibration results above read the full CTD record and are not affected.
- **The SUNA's field gain (0.85 to 0.89) disagrees with its factory saltwater check (1.00).** Open.
- **P45_08's SUNA ran a different onboard calibration file** (`SNA2503H.cal`), so P45_07's calibration cannot be
  carried over: P45_08 needs its own bottles (stated meanwhile as the onboard values, provisional). One SUNA file
  logged continuously for 41.6 h across casts 05 to 08.
- **P45_08's SUNA clock was 6.5 s ahead of the CTD despite the sync.** The CTD's times come from the SBE 19plus's
  own clock (`start_time ... [Instrument's time stamp, header]`), so setting the SUNA from the PC did not set it to the
  CTD. The SUNA stamps water entry +6.7 s (95% CI +2.0 to +13.1 s) and exit +11.4 s (+6.4 to +12.8 s) after the CTD
  over 10 casts, with no drift (-0.05 s/h, p = 0.47); a 6.5 s delay lowers the down/up misfit on 7 of 7 fitted casts
  (12 to 25%, exact sign test p = 0.016); a joint fit of delay and response gives +8.6 s (90% interval 7.7 to
  11.1 s), but puts tau at 0 on 5 of 7 casts, where only the sum (11.1 s) is reliable. The offset is -6.5 s, from water
  entry; were the true clock 8.6 s, the difference would sit in tau, about 1 m at 0.5 m/s. With it, tau on the six
  casts with a nitracline is 6.0 to 6.5 s (step02b, diagnose), as on P45_06 and P45_07, and the 29 s cast 03 is no
  longer slow. The remedy is procedural: set the SUNA and the SBE 19plus from the same PC in one session, and record
  both clocks against GPS before and after each cruise.
- **P45_08's Loop Edit keeps few down-cast scans**: of 143 down-cast frames on cast 01, 37 sit on scans Loop Edit
  kept, and casts 04 to 06 keep 6 to 21, so step03-based fits there rest mostly on the up-casts. To be checked in
  step01's Loop Edit stage.
- **P45_06's bottle depths are targets**; the homogeneous-layer check shows that does not move its calibration.
- **P45_08 cast 09 touched the seafloor** at about 71 dbar. Its two deepest down-cast bins are blanked
  (`ctd_bad_bins.csv`; the deepest read 33.99 PSU against 35.75 to 35.80 above), and its up-cast salinity is off by
  a median 1.36 PSU, consistent with sediment in the conductivity cell. No bottle depends on that up-cast.
- **The top 2 dbar need no flag.** Down against up, the top bin agrees better than the 10 dbar reference band below
  the old Section start (larger on 10 of 42 casts for temperature, sign test p = 0.001; 13 of 42 for salinity,
  p = 0.020), with six P45_07 casts as exceptions, listed in VALIDATION.
- **The ECO's chlorophyll gain differs 2.2-fold between cruises**, and P45_06's upper-layer bottles read low
  against its deeper ones; the `.xmlcon` lacks the ECO's Legacy coefficients. P45_07 lost the ECO entirely from
  cast 13 (both channels at 0 counts for 19 casts). P45_08 lost it on casts 01 to 07 (a baud-rate
  mismatch, fixed on board; casts 08 to 11 normal).
- **The daylight and PAR rules for quenching** agree on 87 to 95% of bins, but move the bottle fits little; the
  daylight rule is kept and both flags are carried.

The field practices these findings call for (clock synchronisation, holds at each bottle, the auto-fire log,
SUNA mounting and flushing, ECO coefficients, monitoring every channel in real time) will be collected in a CTD
operations guide, in preparation.

---

## 7. Adapting it to another CTD or sensor suite

The pipeline is general where it reads data and specific where it was configured. To use it with other
instruments:

1. **Another Sea-Bird CTD** (SBE 911plus, 25plus, another 19plus): step01 works unchanged; supply its `.xmlcon`
   and rebuild the PSAs for its sensors (Align advances, Cell Thermal Mass and Filter differ by instrument; the
   step00a to step00c notebooks help choose them, and `tools/ctm_scan.py` tunes the temperature advance and Cell
   Thermal Mass together from down-cast against up-cast salinity). Record every value in `docs/PROCESSING_PARAMETERS.md`.
2. **Column names.** Readers resolve pressure from `prdM`/`prDM`/`prSM` and a few variants, and PAR from any column
   starting with `par`. Instrument-specific names are listed in each notebook's settings: step07's `TARGETS`
   (`sensor_cols`, for example `flECO-AFL`, `wetCDOM`, `flC`; oxygen `sbeox0Mm/L`), step04's `CTD_VARIABLES` and
   `LAB_RENAME`. Add your sensors' names there.
3. **The 1 dbar grid.** step08 requires SBE Bin Average output in pressure bins (`binavg_bintype = decibars`).
4. **A non-Sea-Bird CTD** cannot use step01. Its data can enter at L1 if converted to `.cnv`-style files with
   the same column names and a Loop Edit `flag` column, and binned to 1 dbar with the bin-type header; the readers
   in `suncat.io.cnv` define what is expected.
5. **Another nitrate sensor or SUNA.** Put its `.cal` in `metadata/calibration/` and name it in the SUNA
   notebooks' settings. The spectral QC thresholds (`QCConfig` in `suncat.nitrate.spectral_qc`) assume a SUNA V2's
   256-channel spectra; check them on a few casts with step00 and step01 before trusting the flags.
6. **No SUNA.** step01, step07, step08 (CTD and chlorophyll only) and step04 to step06 run without it.
7. **Fluorometers.** If the ECO reports Legacy counts, enter its `GetCC` coefficients in the `.xmlcon`; either
   way, step07's bottle calibration is what makes the chlorophyll quantitative.
8. **Location and time.** Nothing assumes the Gulf of Guinea: daylight is local solar time from each cast's
   longitude (`stations.csv`), and the synthetic cruises test the southern hemisphere, east longitudes and the
   equator.

---

## 8. Helper tools

| Script | What it does |
|---|---|
| `tools/suncat_status.py <CRUISE>` | Each step's status for a cruise, the decisions on record and the next step; `--list` for what every step does, `--json` for the control panel; `--hold`, `--release`, `--mark-current` with `--reason`; `--forget` drops a run record |
| `tools/run_notebook.py` | Runs a notebook from the command line with settings overridden (`--set NAME=value`), optionally at another git revision; never writes outputs into the repo |
| `tools/set_suna_time_offset.py`, `set_suna_slow_casts.py`, `set_suna_calibration.py` | Write (or `--show`) the per-cruise SUNA settings in section 4 |
| `tools/make_stations_table.py` | `stations.csv` from the `.cnv` NMEA header fixes, else the nutrient file through the pairing audit |
| `tools/estimate_response_time.py` | A sensor's response time per cast from its own profiles (SUNA or chlorophyll) |
| `tools/diagnose_suna_lag.py` | The SUNA's clock, kind of response and bottle match in one run |
| `tools/compare_match_estimators.py`, `compare_bottle_pairs.py` | Which sensor value best represents a bottle's water; step02b's pairs against the lag diagnosis' |
| `tools/inspect_eco_channels.py` | What the ECO's third channel carries, and scans at the Legacy full range |
| `tools/make_synthetic_cruise.py` | A synthetic cruise built to differ from P45 wherever the code could assume it |
| `tools/make_baseline.py` | Freezes the current products as the regression baseline (local only) |
| `tools/migrate_layout.py` | Moves a cruise between the data-level layouts, checked file by file |
| `build_bottle_nitrate_table.py` | Bottle mode: `.btl` firings to `<CRUISE>_bottle_ctd.csv`, joined to lab nitrate by cast and Niskin |
| `build_bottle_table.py` | Without `.btl`: pairs bottles to casts by time, carries hand flags, reports the CTD's stops against the sheet depths |
| `tools/export_btl_pierre.py <CRUISE>` | `.btl` files to Pierre's 26-column bottle template, the full statistics, and notes on every blank or derived column |
| `tools/compare_products.py <before> <after>` | Compares two cruise product trees file by file and column by column: rows added or removed, values moved, columns changed, files only on one side |
| `tools/near_surface_legs_check.py <CRUISE> ...` | Down against up per 1 dbar bin in the top, regained and reference bands, per cast |
| `tools/ctm_scan.py [CRUISE ...]` | Tunes the temperature advance and Cell Thermal Mass together on down-cast against up-cast salinity, after checking that its Python Align and Cell Thermal Mass reproduce Sea-Bird's files; `--fine`, `--validate-only` after a sandbox reprocess |
| `tools/ctm_downup.py`, `tools/ctm_effect.py` | A sandbox reprocess against the products: down/up salinity in the 1 s files, and how far the 1 dbar salinity, density and temperature moved |
| `tools/export_dataset.py <CRUISE>` | The cruise's L3 profiles as files to deposit: CF netCDF and CSV with an IODE quality flag on every value, into `L3/export/` ([`docs/DATA_EXPORT.md`](docs/DATA_EXPORT.md)) |
| `combine_readable_profiles.py` | Stacks step04's readable tables into one cruise table |
| `cnv_to_csv.py`, `verify_reproducibility.py`, `step03_run_report.py` | `.cnv` to CSV; compare two step01 runs; a readable step03 report |

---

## 9. Tests, baseline and CI

`pytest -q` runs the suite (391 passed and 2 skipped on a machine with the cruise data, 31 Dec 2026; tests that need cruise data or
the Sea-Bird software skip elsewhere). GitHub Actions runs it on Python 3.10 to 3.12 on every push. Notebook tests
run the real notebooks on synthetic cruises through `tools/run_notebook.py`. `tools/make_baseline.py` freezes the
current L2 products under `tests/baseline/local/` (git-ignored); `tests/test_baseline_products.py` then reports any
product that changes, so a change that moves a number is reviewed before the baseline is frozen again.

Workflow: each piece of work on a fresh branch from `main`, one squash-merged pull request each. Versions are
calendar versions, `YYYY.M.D` (non-zero-padded), tagged `YYYY.M.D` on `main` (no `v`) and set in `pyproject.toml`,
`CITATION.cff` and `suncat.__version__`; each release is archived by Zenodo with a DOI ([`docs/RELEASING.md`](docs/RELEASING.md)).

---

## 10. Known gaps and planned work

- **Oxygen.** The SBE 43 path in step07 waits for Winkler titrations.
- **SUNA Stage 1 re-derivation** (`STAGE1_MODE = "tsp"`, Sakamoto et al. 2009) is work in progress and needs
  `SNA2503E.cal`, the file the onboard nitrate was computed with; keep `"onboard"`.
- **Open questions** carried in VALIDATION: the SUNA's factory against field gain, the ECO's Legacy coefficients
  and third channel, P45_06's upper-layer chlorophyll. The temperature alignment and Cell Thermal Mass settings
  of Dec 2026 await Drew's and Pierre's review, and P45_09 will be their first test on data they were not tuned on.
- **Package migration.** Parts of the notebooks still carry their own code that belongs in `suncat`.
- **Two root variables.** `project_paths.py` reads `CTD_PIPELINE_ROOT`, `suncat.config` reads `SUNCAT_CTD_ROOT`; one
  should go.

---

## References

**CTD and SUNA nitrate**

- Johnson, K. S., & Coletti, L. J. (2002). In situ ultraviolet spectrophotometry for high resolution and long-term
  monitoring of nitrate, bromide and bisulfide in the ocean. *Deep-Sea Research I, 49,* 1291 to 1305.
- Sakamoto, C. M., Johnson, K. S., & Coletti, L. J. (2009). Improved algorithm for the computation of nitrate
  concentrations in seawater using an in situ ultraviolet spectrophotometer. *Limnol. Oceanogr.: Methods, 7,*
  132 to 143.
- Sakamoto, C. M., et al. (2017). Pressure correction for the computation of nitrate concentrations in seawater
  using an in situ ultraviolet spectrophotometer. *Limnol. Oceanogr.: Methods, 15,* 897 to 902.
- Plant, J. N., et al. (2023). Updated temperature correction for computing seawater nitrate with in situ
  ultraviolet spectrophotometer and submersible ultraviolet nitrate analyzer nitrate sensors. *Limnol. Oceanogr.:
  Methods, 21,* 581 to 593.
- Zheng, B., et al. (2024). Bias-corrected high-resolution vertical nitrate profiles from the CTD rosette-mounted
  SUNA. *Limnol. Oceanogr.: Methods, 22,* 889 to 902.
- Sea-Bird Scientific. SBE Data Processing manual and application notes; ECO V2 user manual (Legacy output,
  appendix A); SUNA V2 manual.
- GO-SHIP / WOCE Hydrographic Programme. CTD operations guidance, including the surface soak.

**Chlorophyll fluorescence and oxygen**

- Roesler, C., et al. (2017). Recommendations for obtaining unbiased chlorophyll estimates from in situ
  chlorophyll fluorometers. *Limnol. Oceanogr.: Methods, 15,* 572 to 585.
- Lorenzen, C. J. (1966). A method for the continuous measurement of in vivo chlorophyll concentration.
  *Deep-Sea Research, 13,* 223 to 227.
- Holm-Hansen, O., et al. (1965). Fluorometric determination of chlorophyll. *ICES J. Mar. Sci., 30,* 3 to 15.
- Welschmeyer, N. A. (1994). Fluorometric analysis of chlorophyll a in the presence of chlorophyll b and
  pheopigments. *Limnol. Oceanogr., 39,* 1985 to 1992.
- Kiefer, D. A. (1973). Fluorescence properties of natural phytoplankton populations. *Marine Biology, 22,*
  263 to 269.
- Falkowski, P., & Kiefer, D. A. (1985). Chlorophyll a fluorescence in phytoplankton: relationship to
  photosynthesis and biomass. *J. Plankton Research, 7,* 715 to 731.
- Cullen, J. J. (1982). The deep chlorophyll maximum: comparing vertical profiles of chlorophyll a. *Can. J.
  Fish. Aquat. Sci., 39,* 791 to 803.
- Schmechtig, C., et al. (2018). BGC-Argo quality control manual for the chlorophyll-a concentration.
- Carpenter, J. H. (1965). The Chesapeake Bay Institute technique for the Winkler dissolved oxygen method.
  *Limnol. Oceanogr., 10,* 141 to 143.
