# Changelog

All notable changes to this project are documented here. Releases up to 0.1.0 used semantic versioning;
from November 2026 versions are calendar versions, `YYYY.M.D` (README, section 9).

## [Unreleased] - Nov 2026

### Added
- `tools/export_dataset.py` and `suncat.export`: a cruise's L3 profiles as files to deposit, into `L3/export/` (new product `dataset_export`): CF-1.8 and ACDD-1.3 netCDF (profile x 1 dbar pressure, written with scipy, no new dependency), a CSV of the same values with positions, and a variables table. Every measured value carries an IODE flag (1 good, 2 not evaluated, 3 questionable, 4 bad, 9 missing) set from the pipeline's own QC: oxygen 2 until Winkler, nitrate 2 on a provisional calibration and 3 where the legs disagree or the SUNA is slow, chlorophyll 3 where quenching is possible or above the calibration's range, 4 where `ctd_bad_bins.csv` blanked a bin. Global attributes from a git-ignored `metadata/dataset_attributes.json` (template in `cruises/_TEMPLATE/metadata/`). `docs/DATA_EXPORT.md` describes the files and the rules. Tests: tests/test_dataset_export.py.
- `tools/ctm_scan.py`: tunes the temperature advance (Align CTD) and Cell Thermal Mass together, scored by thermocline down-cast against up-cast salinity at the same temperature (median over casts), with a bootstrap over casts; it first checks that its Python Align CTD and Cell Thermal Mass (`suncat.sbe.emulate`) reproduce Sea-Bird's Align_CTD and Cell_tm files at the settings in their headers, and stops if they do not. `tools/ctm_downup.py` (down/up in the 1 s files, products against a sandbox reprocess) and `tools/ctm_effect.py` (how far 1 dbar salinity, density and temperature moved, by gradient and pressure band). `suncat.qc.downup` holds the down/up measure, `suncat.io.cnv.read_cnv_fields` reads rows whose fields touch. No new dependency (PSS-78 from `suncat.calc.salinity`). Tests: tests/test_ctm_tools.py.
- `tools/data_guard.py` and `.github/workflows/data-guard.yml`: no data or instrument files outside an allowed list, nothing else in real cruise folders, no notebook outputs, nothing over 2 MB, no token-shaped text. `--install-hook` runs it before every commit; GitHub runs it on every push and PR. `tests/test_data_guard.py`.
- `tools/compare_table.py`: two versions of a table cell by cell (row, column, before, after); `--panel CRUISE STEP` for the panel's last copy. The panel saves each run's log and result beside the copy and shows the last run.
- Control panel: `processing_scripts/notebook/SUNCAT_control_panel.ipynb` on `suncat.panel`, with Results, Run and Learn views. Runs only rerun-safe steps, after a confirmation; copies the outputs it replaces and compares them afterwards (byte-identical, or which columns moved and by how much); hold, release and mark current with a reason, now also recording who (`by`). Sea-Bird processing and decisions stay outside it. `tests/test_panel.py`.
- `suncat.run_record`: each step's inputs recorded by content after `tools/run_notebook.py` runs it (`--no-record` to skip), so out of date means an input changed, not that it was rewritten; steps with no record say "file times only". Held steps (`metadata/held_steps.csv`) and steps marked current, each with a reason, via `tools/suncat_status.py --hold / --release / --mark-current`. The station positions decision counts rows with `lat_deg` filled.
- `Start-SUNCAT.ps1` opens JupyterLab in the repository with `.venv`, after checking for JupyterLab, the widgets, nbstripout and its git filter; the `lab` extra installs them. Groundwork for the control panel.
- `suncat.catalog` and `tools/suncat_status.py`: every step of a cruise in one list (purpose, inputs, outputs, how to run it) and, per cruise, each step's status (done, out of date, ready, waiting, not applicable yet), the decisions on record and the next step. First piece of the control panel for technicians, students and supervisors. Tests: tests/test_catalog.py (also fails when a new cruise notebook is not in the catalogue).
- `metadata/ctd_bad_bins.csv` and `suncat.qc.bad_bins`: bins blanked for a known instrument problem (cast, pressure range, `all` or variable patterns, reason). step08 blanks them in every measured column of the grid, nitrate and chlorophyll included; step04, step05 and step06 where they read the 1 dbar files. The reason goes beside the bins (`bad_bin_reason`, `Bad_bin_reason`); a cast with no row is written byte for byte as before. First use: P45_08 cast 09, bottom contact, from 70.5 dbar. VALIDATION records it and the top-2-dbar check (no flag). Tests: tests/test_bad_bins.py.
- step01 takes `--cruise`, `--bottles`/`--no-bottles` and `--run`/`--dry-run` from the command line (`suncat.sbe.run_options`), so a script can process a cruise without editing the file. With no options the file's values apply, as before. A cruise ID must be letters, digits and underscores and must name an existing folder under `cruises/`. First use: the sandbox reprocess job. Tests: tests/test_step01_run_options.py.
- `docs/P45_08_PREDICTIONS.md`: the SUNA gain, offset, bottle depth offset and lag-correction results expected for
  P45_08, with what counts as a miss, written before its bottle nitrate arrived; a results table to fill in.
- `suncat.sbe.afm` reads an SBE 55 auto-fire log and counts the firings DatCnv can place in the cast (a nonzero scan
  field or recorded scan lines). step01 processes a cast profile-only, with a NOTE saying why, when its `.afm` has
  none: P45_07_CTD_05.afm lists six 'user cmd' records at one second (16:49:44, 5 s before the SBE 55 status was
  read for the upload), each with scan field 0 and blank scan lines, and its bottle mode ended in "Bottle Summary
  FAILED". No bottle sample comes from that cast. Tests: tests/test_afm.py.
- `tools/check_sbe_settings.py CRUISE`: the Bin Average settings (exclude bad scans, minimum scans per bin), Sea-Bird
  version and dates in each 1 s and 1 m file's header, casts grouped by settings, with the expected setting flagged.
- step03 leaves a SUNA frame's temperature, salinity and pressure empty when the nearest CTD 1 s record is more
  than 5 s away across a moving stretch (`suncat.ctdmatch.trusted`; a hold within 1 dbar still counts). P45_06's
  Dec 2026 rerun, with a 1 s Bin Average that excluded Loop-Edit-flagged scans, gave CTD_04's up-cast frames at
  90 dbar a pressure of 1.1 dbar from a second 320 s away. Tests: tests/test_ctdmatch.py,
  tests/test_check_sbe_settings.py.
- `tools/compare_products.py BEFORE AFTER`: a cruise's L1 to L3 products before and after a reprocessing, rows
  matched on a key (scan, time, or pressure for bin files), reporting rows added, removed and moved per file and
  folder. `tools/near_surface_legs_check.py CRUISE`: down against up per 1 dbar bin in the top 2 dbar, the depths
  the Dec 2026 Section change regained, and a reference band below, with a sign test across casts.
  Tests: tests/test_reprocess_tools.py.

### Changed
- Release tags are `YYYY.M.D`, without a `v`: the Zenodo sandbox trial (2 Jan 2027) showed that Zenodo takes a record's version from the tag, so a `v` would make the DOI's version differ from the package's. The trial is recorded in `docs/RELEASING.md`.
- Documentation brought up to date before the first release: the README no longer says the PSAs are untracked, states the 1 Jan 2027 rebuild, P45_08's gridding and the current test count; `README_suncat.md` names the MIT licence; the sandbox trial steps in `docs/RELEASING.md` follow Zenodo's current menus.
- Release preparation: `CITATION.cff` carries the author's ORCID; `suncat.__version__` (printed by `suncat --version`) now equals the package version instead of 0.0.0, and `tests/test_citation_metadata.py` checks it; `docs/RELEASING.md` has the steps for a trial release on the Zenodo sandbox before the first real one.
- Temperature alignment and Cell Thermal Mass: Align CTD advances temperature +0.575 s (was +0.5 s) and Cell Thermal Mass uses alpha 0.015, 1/beta 9.0 (was 0.03 / 7.0, Sea-Bird's defaults), in `psa/02_alignctd.psa` and `psa/04_celltm.psa`. Tuned on 52 casts of P45_06 to P45_08: the thermocline down-cast minus up-cast salinity went from -0.033 PSU (median) to +0.0005, smaller in 50 of 52 casts; the manual's typical 0.04 / 8.0 for a 19plus V2 made it -0.051, so it was tried and not adopted. A sandbox reprocess confirmed it in Sea-Bird's own output. Rebuilt products move: 1 dbar salinity up by 0.003 to 0.005 PSU (median per cruise) and up to 0.05 to 0.06 PSU in the sharpest thermocline bins, temperature by up to 0.04 to 0.06 degC there (the extra 0.075 s of advance), sigma-theta by up to 0.06 kg/m3. Decided by Reez on 31 Dec 2026, Drew and Pierre to review; details and limits in `docs/VALIDATION.md`. step00c's fixed temperature advance follows the production value. `tools/near_surface_legs_check.py`'s docstring no longer says the 1 s files leave out Loop Edit's flagged scans (they keep them, `08d_binavg_1s_full.psa`).
- From the agent review of #96: the key-file rule matches renamed copies again (`id_rsa.bak`, `id_rsa_old`) and excludes only public halves (`*.pub`), after #96 had narrowed it to exact names; submodules are found by their git mode (160000) and fail the check, tested with a real submodule entry; the remaining key-file names are tested. `tests/test_panel.py`: the notebook test asks that a cell loads the panel, not that there is exactly one cell (the nightly run of 28 Dec 2026 failed on an empty cell added in JupyterLab).
- Follow-ups from the agent reviews of #94 and #95. `tools/data_guard.py`: a path it cannot read (a submodule) now fails the check instead of passing with a warning; the key-file rule matches private key files only (`id_rsa`, not `id_rsa.pub`) and lets `.env.example`, `.env.template` and `.env.sample` through; a second forced hook install in the same second no longer collides; `.gitkeep` is allowed at any depth in cruise folders (it was two levels), written down; the memo's comment says it has been public since Oct 2026; tests for the memo exemption, unread paths and the remaining key-file names. `tools/diagnose_suna_lag.py`: the docstring keeps to behaviour and the P45_06 numbers live in this CHANGELOG with where they were checked; tests for a frame at exactly 1 dbar and a file with no leg column.
- `tools/data_guard.py`, from the agent review of #90: allowed paths now match within one folder (`*`) or across folders (`**`) as written (before, `*` crossed folders); more data and document types, file names that hold keys (`.env`, `*.pem`, `id_rsa`), and more key shapes (OpenAI-style, Google, Slack, Hugging Face, PGP); pasted images in notebooks; `--install-hook` keeps a hook it did not write (`--force` moves it aside); paths it cannot read are reported. The docs now say what the GitHub check does not do: it blocks a merge only if required by branch protection, and a pushed file counts as published. `docs/CTD_pipeline_v2_decisions_memo.docx` is allowed by name (public since Oct 2026).
- `tools/diagnose_suna_lag.py`: the cast conditions (duration, temperature range, coldest temperature) use leg frames deeper than 1 dbar. step03 labels everything after the bottom "up", so after the 11 Dec 2026 rebuild the up leg ended with 24 to 141 s at the surface on P45_06 and the duration measured that. Checked on P45_06 on Reez's machine (28 Dec 2026; the surface tails from a one-off leg-extent check, the rerun with `tools/compare_table.py --panel P45_06 lag_diagnosis`; cruise outputs are not kept in this repository): the tail was 24 to 141 s, and on each of the ten casts whose duration had grown since the 11 Dec rebuild (by 12 to 104 s) it was at least as long as the growth; rerunning with the change, each cast's duration fell by its surface tail to within 0.1 s, the temperature range moved by up to 0.39 degC (casts 07 and 11), and no fit column (tau_s, L_m, rss, rms) changed. The 1 dbar threshold (SURFACE_DBAR) is a choice; a cast that never goes deeper gets no conditions.
- SciPy is a required dependency (`requirements.txt`), so the exact t, Wilcoxon and Mann-Whitney tests run in a correct installation. The fallbacks are kept and still say so when they run: a normal approximation in diagnose_suna_lag and step00e, and no Wilcoxon test in compare_match_estimators. requirements-lock.txt is plain text again (it had been saved as UTF-16 by PowerShell); its only change in pins is scipy==1.18.1.
- `tools/compare_table.py`: no change is printed for a cell that is empty before or after (was `(+nan)`).
- Station positions is no longer run from the panel: stations.csv holds hand-filled positions and the tool only prints without --write, so a panel run was a dry run recorded as a run (found 15 Dec 2026 on P45_06). Steps run by a person carry a `manual` note. A run that writes none of its outputs is not recorded (panel and run_notebook). `suncat_status.py --forget STEP`.
- `suncat.catalog`, from its first real run on P45_07 and P45_08: the merge no longer needs `suna_cast_map.csv` (step02 proposes one by time overlap); positions count only when `lat_deg` (or the cast summary's `latitude_start`) is filled, so P45_08's empty stations.csv no longer makes the sections "ready"; an out-of-date step names the newer input and both dates.
- Docs: README brought up to date for three cruises (P45_08), the 12 Dec 2026 rebuild from raw files, the bad-bins file, step05's DCM rule, P45_08 cast 09 and the top-2-dbar check, and two tools. `CITATION.cff` renamed to SUNCAT with the package's calendar version; `docs/RELEASING.md` sets out the Zenodo DOI release; `tests/test_citation_metadata.py` keeps the two versions equal.
- Docs: the step01 walkthrough states SBE Data Processing 7.26.7, the version installed and used for the 11 Dec 2026 reruns (it said 7.26.4). VALIDATION records P45_08's ECO outage on casts 01 to 07 (baud-rate mismatch, fixed on board; casts 08 to 11 normal).
- step05 reports no DCM when the fluorescence never rises above zero or varies by less than 0.05 mg/m3 over the cast (`DCM_MIN_RANGE_MG_M3`), and says why in a new `dcm_note` column and the per-cast sidecar. A dead fluorometer reads one constant (P45_07 casts 13 to 31, P45_08 casts 01 to 07), so its "maximum" was the first bin: P45_08 casts 01 to 07 had a DCM at 0.85 to 1.29 m with fluorescence -0.3966. Other diagnostics and casts are unchanged. Test: tests/test_step05_dead_fluorometer.py.
- `tools/export_btl_pierre.py` in cruise mode reads cast positions the way step06 and step08 do (`suncat.casts.read_cast_positions`: the cruise's cast summary, else `stations.csv`); it read `stations.csv` only, so P45_07, which has a cast summary and no `stations.csv`, came out with blank latitude and longitude. `position_source` names the file. `--stations` still overrides. Test in tests/test_btl_export.py.
- `productivity/step07_npq_comparison`: without an extracted-chl file (a cruise whose chlorophyll bottles are not back, P45_08) it now says so and writes nothing, as `step07_productivity_calibration` does, instead of stopping on `.groupby` of `None` (found by the 12 Dec P45_08 sandbox reprocess). With a chlorophyll file its output is unchanged (the `_EXAMPLE` comparison table is byte-identical). Test: `tests/test_no_chla_cruise.py`.
- Docs: VALIDATION states that P45_06 (all clean bottles) and P45_07 (homogeneous layer) use different bottle selections, with P45_06's homogeneous-fit interval (gain 0.854, 95% CI 0.753 to 0.954; adopted 0.880 inside it) and what stating it instead would change (+0.18 uM near zero to +4% at 13.5 uM). Which step03 made each calibration is now named; a stale "3.6% below 0.886" now reads against the adopted 0.880. No product changed.
- `tools/compare_products.py`: an empty cell on both sides of a text or flag column now counts as equal. Under pandas 3 the old comparison counted every such cell as moved, even between identical files; numeric columns were never affected. Text and flag columns reported as moved in comparisons before this fix may be this artefact (found by the agent's 12 Dec P45_06 sandbox reprocess). Tests in `tests/test_compare_products.py`.
- All three cruises reprocessed on 11 Dec 2026 (new machine, SBE Data Processing 7.26.7.129) with the new Section
  start and the 1 s PSA restored to keep every second. Against the earlier products (P45_06, `tools/compare_products.py`):
  the Sea-Bird stages to Filter are identical; Section, Loop Edit and Derive gain 1853 scans at the top of the casts and
  lose 5, with no shared value changed but one Loop Edit flag on cast 01's new first scan; L2/SUNA regains the rows the
  holey 1 s record lost. What else moved, each traced:
  - 1 s bins start at the file's first scan, so a start moved by a fraction of a second shifts every bin by it
    (casts 03, 06 and 09, moved by whole seconds, keep identical shared bins).
  - P45_06's 1 m files of 26 Sep 2026 held values interpolated to the exact bin centre (pressure 2.000, 3.000, ...);
    they now hold Bin Average's means at the bin's mean pressure, as P45_07 and P45_08 always did. The settings and the
    PSA are unchanged, and what did the interpolation is not found. The readable and combined tables' `Pressure_db`
    is now the bin's mean pressure (`docs/PROCESSING_PARAMETERS.md`).
  - The no-NPQ chlorophyll calibration (`productivity_noNPQ`) fits 23 bottle pairs instead of 17: the regained tops
    give sensor values at the 5 m bottles of P45_06 casts 02, 03, 06, 08, 10 and 11. The NPQ-screened fit excludes
    those bottles and is unchanged in its pairs.
  - P45_06's SUNA calibration was refitted on every run (`fit`): 0.880 / -0.50 (26 of 27 bottles) against 0.886 /
    -0.59 before, moving every `no3_qc` by new = 1.0071 x old - 0.109 uM. It is now `adopted` at those values, so it
    changes only when restated. `_audit/suna/P45_06__suna_calibration_stats.csv` (26 Oct, n 7) is not what step03
    applies.
  - P45_07 casts 01, 12, 17 and 28, the four without an `.afm`, were converted on 27 Oct with the June 2026 backup
    Data Conversion PSA, which applies the oxygen tau correction (`datcnv_ox_tau_correction = yes` in their headers);
    the other 27 casts used the bottle PSA, without it. Since the fallback fix of 2 Dec (the same fault on P45_08) all
    31 convert without it: only `sbeox0Mm/L` moves on those four, by up to 15 to 49 umol/L at single scans. The June
    backups are moved out of `psa/`, and `psa/01_datcnv.psa` is tracked as the source step01 derives both Data
    Conversion PSAs from.
  - `combine_readable_profiles.py` had not been run since 20 Nov 2026, so the combined tables lacked the regained
    depths; it is run after the readable tables (README section 4, row 12).
  The P45_07 response and bottle-depth results were rechecked on the reprocess (README section 6): best bottle depth
  offset -2.0 m (90% interval over casts -2.5 to -1.0 m, 50 bottles; -1.5 m before), the same slow casts, idle time
  against tau rho +0.48 with depth held fixed (p = 0.010), and the time-or-flushing question still undetermined.
  The local baseline was re-frozen after these checks.
- `tools/compare_products.py` matches bin-averaged .cnv files (1 m and 1 s) bin for bin: their pressure and time are
  means that move when a bin's scans change, so as keys they reported whole files as added and removed.
- The Sea-Bird PSA files in `psa/` are tracked in git (`.gitignore` no longer ignores `*.psa`; the derived
  `01_datcnv_bottles.psa` and GUI `.bak_` copies stay out). step01's preflight stops if `08d_binavg_1s_full.psa`
  excludes bad scans or keeps fewer than every second, or `08b_binavg_1m_down.psa` does not exclude them
  (`suncat.sbe.psa_settings`). Between 26 Sep and 27 Oct 2026 the 1 s PSA was saved with "Exclude scans marked
  bad" and 2 scans per bin; P45_07 (27 Oct), P45_08 (9 Dec) and P45_06's Dec rerun were binned so. Tests:
  tests/test_psa_settings.py.
- `tools/section_onset_dryrun.py` says which rule made each current Section file (`made_by`); it warns only when a
  file matches neither. `tools/compare_products.py` reports a file it cannot read as a table instead of stopping.
- Section (step01) starts each cast at the final descent from near the surface (`suncat.section.final_descent_start`).
  The old start stopped at the first pause in the descent or fell back to the 8 dbar crossing after a bottom stall,
  cutting the top of most down-casts (P45_06: 9 of 11 casts at 8 dbar; P45_07 cast 06 from 114.7 of 130.5 dbar).
  The old rule is kept as `suncat.section.legacy_descent_onset`; `tools/section_onset_dryrun.py` prints both per
  cast without changing files. The shallow-cast floor only reports a start deeper than 5 dbar on a cast under
  35 dbar; it no longer starts at the first 5 dbar crossing, which lay before the soak (P45_07 casts 24 to 26). ctd_lib and the step00d/step00e audits use the same rule, so the audit still
  reproduces step01. Section reads pressure by numbers, not whitespace, since a value can fill its fixed-width
  field and touch the next (the unused flECO-AFL1 channel). Tests: tests/test_section_onset.py,
  tests/test_section_onset_dryrun.py. Products change once step01 is rerun.
- SUNA profile analyses run on the clock-corrected profiles (Dec 2026, Pierre Marrec's request). The co-located
  product (`suncat.nitrate.colocation`, step02_suna_colocation) carries each CTD quantity as logged and
  clock-corrected (`pressure_db_clock`, `leg_clock`, `suna_time_offset_s`); a frame belongs to a cast by its logged or
  corrected time, so a late clock no longer drops the end of the up-cast. step03_suna_bottle_calibration fits on the
  corrected depths and prints the fit on the logged ones beside it. step02c is rewritten: the down/up mismatch as
  logged against clock-corrected per cruise, a paired test by cast, an equivalent delay against step02b's tau, and
  the response kind from tools/diagnose_suna_lag.py; its earlier verdict ("near-total cell memory", remount the SUNA)
  was printed text resting on uncorrected times and is withdrawn.
- A cruise without bottle nitrate yet (P45_08) gets its SUNA timing diagnostics: step02b fits tau with no stated
  calibration (a gain and an offset leave tau unchanged; only the gain check and the bottle overlay need one), and
  step03_nitrate_qc writes L2/nitrate under an `adopted` calibration without a bottle table (a `fit` still stops
  after Stage 1). tools/diagnose_suna_lag.py moves to run-order row 8b, after step03_nitrate_qc, and says so when
  L2/nitrate is missing. P45_07's stated calibration is now the clock-corrected homogeneous-layer fit, 0.880 / -0.04.
  Tests: tests/test_no_bottle_cruise.py.
- Data levels: calibrate and flag at native resolution (L2), grid once (L3); every folder defined in
  `project_paths.py` and pinned by `tests/test_layout.py`; cruises moved with `tools/migrate_layout.py`.
- SUNA Stage 3 calibration stated per cruise in `metadata/suna_calibration.json` (`fit` or `adopted`), clock
  offsets in `suna_time_offsets.csv`, slow casts in `suna_response.csv`, each written by its tool.
- Homogeneous-layer SUNA calibration needs 3 clean frames on each leg (P45_06: gain 0.877 to 0.862).
- step07 applies the chlorophyll calibration to every scan; its printed inference no longer reads the gain as a
  factory error (the ECO V2 sent Legacy counts the `.xmlcon` coefficients do not match).
- step04's readable tables moved to `L3/CTD/profiles_readable`; step04 plots the production nitrate and the
  calibrated chlorophyll from step08's grid (it had plotted the cross-check nitrate), and its tables carry both.
- step02 finds SUNA files whatever the case of `.csv` (none were found on a case-sensitive file system).
- step08 counts the daylight-rule NPQ bins on casts without a PAR channel too.
- `cruises/_EXAMPLE` runs the whole path after step01 (Derived files, bin-type headers, `suna_calibration.json`,
  `stations.csv`), checked by `tests/test_example_cruise.py`; `station_coords.csv` retired for `stations.csv`.
- step01 blanks the input and output folders, output file and name append in its working PSA copies (a bottle PSA
  saved with name append `_test` gave `<cast>_test.ros` on P45_08, so no cast got a `.btl`); renames DatCnv's `.ros`
  and `.bl` with its `.cnv`; converts a cast again in profile mode when bottle-mode DatCnv writes nothing; reports a
  missing `.ros` on a cast with an `.afm` as a failure (it had read "no bottle firings"). `fix_psa_output_paths.py`
  retired.
- step01 builds the no-`.afm` profile DatCnv PSA from `01_datcnv_bottles.psa` first (the June 2026 `.bak` it used
  had oxygen tau correction ON, against OFF for the bottle casts and in PROCESSING_PARAMETERS, so P45_08 casts 06,
  09 and 10 were converted differently); processes a cast whose `.afm` holds no firings profile-only, saying so
  (P45_08_CTD_09: SBE 55 header only); warns about Sea-Bird files in L0 with no extension (P45_08_CTD_01); renames
  Bottle Summary's lower-case `.btl` to the cast id.

### Added
- `tools/export_btl_pierre.py` and `suncat.btl`: `.btl` files to Pierre's bottle template with the full statistics;
  Sea-Bird's derived values where Bottle Summary wrote them, its formulas otherwise, every source stated.
  Cast ids in the pipeline's spelling whatever the file's case; stray `.btl` (a GUI run's `_test`) skipped; depth at
  the `07_derive.psa` latitude when a cast has no position.
- step02b (SUNA response time and the lag-aware bottle test), SUNA step04 (clock lag), step08 (L3 gridding).
- Per-bin down/up nitrate check in step08 (`nitrate_updown_uM`, `nitrate_hyst_flag`).
- SUNA spectral QC: surface breaks inside the CTD's wet interval, out-of-water windows per cast.
- Bottle pairing with hand flags and a temperature check; stop detection in the CTD record (`suncat.stops`).
- `chl_above_cal` and `chl_cal_max`; NPQ by PAR beside the daylight rule (`chl_npq_risk_par`), and step07's
  comparison fit under it.
- Tools: `make_stations_table.py`, `inspect_eco_channels.py`, `make_synthetic_cruise.py`, `run_notebook.py`,
  the `set_suna_*` scripts, response and lag diagnostics.
- Docs: the instrument suite and its configuration, adapting the pipeline to other instruments, the two cruises'
  results and open questions (`docs/VALIDATION.md`).

## [0.1.0] - 2026-10-27

Initial public release.

### Added
- Cruise-centric L0/L1/L2/L3 processing of Sea-Bird CTD casts (step01): the SBE chain DatCnv, Filter,
  Align, Cell Thermal Mass, Section (Python soak and equilibration-dip removal), Loop Edit, Derive, and
  Bin Average (1 m downcast and 1 s full cast), with bottle (auto-fire) mode.
- SUNA nitrate path: spectral QA/QC front-end (SUNA step00 inventory and step01 spectral QC producing
  the per-frame `suna_L1_clean` flag), CTD/SUNA time co-location and merge (step02), and the
  Zheng (2024) bias-corrected nitrate QC (step03) producing the L3 product.
- Productivity calibration (step07): in-situ chlorophyll fluorescence against extracted chlorophyll-a
  with non-photochemical-quenching handling, and a coded but dormant SBE 43 versus Winkler oxygen path;
  NPQ-sensitivity variants (step07_noremoval, step07_npq_comparison).
- Visualization and diagnostics: profile plots (step04), profile diagnostics (step05), and cross-shelf
  hydrographic sections (step06), with interactive explorers.
- Shared path and calibration resolver (`project_paths.py`); cruise `_TEMPLATE` skeleton and input
  templates for nitrate, chlorophyll, Winkler oxygen, and station coordinates.
- Synthetic `_EXAMPLE` cruise for end-to-end runs without real data, and a validation record
  (`docs/VALIDATION.md`).
- pytest suite (`ctd_lib` parsers and seawater functions, bottle table) and GitHub Actions CI across
  Python 3.10 to 3.12.

### Notes
- Nitrate and chlorophyll calibrations are provisional: small bottle counts (7 to 10) from a single
  cruise (P45_06). See `docs/VALIDATION.md` for the numbers and limitations.
- Cruise data is not included; it is available on reasonable request (see the README).
