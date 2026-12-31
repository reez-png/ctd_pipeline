# Validation record

What the pipeline recovers, so a run can be checked against known values. Three layers: synthetic data with a
planted truth that anyone can run, the two real cruises (P45_06, April 2026; P45_07) with the numbers the
pipeline gives on them, and the tests. Every calibration here rests on a modest number of bottles from one
shelf; the limitations are stated in section 4. Numbers are as of 20 Nov 2026.

## 1. Synthetic data (reproducible by anyone)

**`cruises/_EXAMPLE`** (three casts; the SUNA is planted to read `SUNA = -1.10 + 0.879 x true nitrate`, the
fluorometer `1.14 x true chlorophyll`). The whole path after step01 runs on it (`tests/test_example_cruise.py`):

| Notebook | A correct run gives |
|---|---|
| `suna/step00_suna_inventory` | 633 frames in 3 files; 90 warm-up frames flagged |
| `suna/step01_suna_spectral_qc` | 543 of 633 frames L1-clean (85.8%) |
| `step02_merge_ctd_suna` | 3 of 3 casts paired |
| `suna/step02_suna_colocation` | 633 of 633 frames matched to casts; clock check 1.0 s |
| `suna/step03_suna_bottle_calibration` | 7 homogeneous bottles of 10 matched; `SUNA = -1.131 + 0.8788 x bottle`, R2 0.9999 |
| `step03_nitrate_qc` (fit mode) | a1 0.882, a0 -1.15 (10 bottles); RMSE 1.76 to 0.04 uM |
| `productivity/step07_productivity_calibration` | gain 1.127 (95% CI 1.124 to 1.131), n 6 |
| `step08_grid_l3` | 3 casts gridded; no bin flagged by the down/up check (the example's SUNA has no lag) |

The fits recover the planted SUNA gain to within 0.3% and offset to within 0.06 uM, and the chlorophyll gain to
within 1.1%. Until Nov 2026 the example ran only the SUNA QA path (step02 found no SUNA files on a case-sensitive
file system; no `suna_calibration.json`, `Derived` files or bin-type header).

**`tools/make_synthetic_cruise.py`** writes cruises built to differ from P45 wherever the code could assume it
(another cruise id, three-digit cast files, `prDM`, a cast without Loop Edit flags, mean-pressure bins, the
southern hemisphere east of Greenwich, the equator). `tests/test_synthetic_cruise.py` runs step07, step08 and
step06 on them, and checks that the down/up nitrate check raises no false flags.

The synthetic spectra are not physically calibrated, so keep `STAGE1_MODE = "onboard"`.

## 2. The two cruises

Both cruises used the same instruments under the same `19-8460.xmlcon` (`docs/PROCESSING_PARAMETERS.md`).

### SUNA nitrate (step03, Stage 3 of Zheng et al. 2024: `N_QC = (N - a0) / a1`)

Both cruises below were calibrated on their own bottles. P45_08's bottles are the first out-of-sample test; what
they are expected to show was written down before they arrived: [`P45_08_PREDICTIONS.md`](P45_08_PREDICTIONS.md).

| | P45_06 | P45_07 |
|---|---|---|
| Calibration mode (`metadata/suna_calibration.json`) | adopted (11 Dec 2026), from `step03_nitrate_qc`'s all-bottle fit (`fit` mode) to this cruise's bottles | adopted, from `suna/step03_suna_bottle_calibration`'s homogeneous-layer fit |
| a1 (gain), a0 (offset) | 0.880, -0.50 uM (11 Dec 2026 reprocess: 26 of 27 bottles, 20 below 2 uM, 2 at 2 to 8, 4 above 8; S2 20 m flagged); 0.886, -0.59 before | 0.880, -0.04 uM (Dec 2026; 0.89, -0.39 before) |
| Homogeneous-layer fit (bottles where down- and up-cast agree within 2 uM) | 0.862, -0.52 (13 bottles, 4 above 2 uM) | 0.891, -0.40 without cast 15 (5 bottles); 0.957, -0.53 with it (depths as logged) |
| The same fit on clock-corrected depths (Dec 2026) | 0.854 (95% CI 0.753 to 0.954), -0.65 (-1.33 to +0.03), R2 0.966 (14 bottles, 5 above 2 uM; leave-one-out gain 0.834 to 0.874; clock offset -5 s, assumed) | 0.880 (95% CI 0.821 to 0.939), -0.04 (-0.55 to +0.47), R2 0.978 (24 bottles, 13 above 2 uM; leave-one-out gain 0.869 to 0.915) |
| step02b (lag-aware) | down-cast fit 0.839 | 52 bottles: lag-free 0.878 (95% CI 0.814 to 0.941), lag-corrected 0.908 (0.843 to 0.974) |
| Bottle depths | sample-sheet targets (fired on the move, no `.afm`) | fired depths from the `.afm` firing record |
| Flagged bottles | S2 20 m | cast 30, 79 m (probably water from about 30 m) |

**Why the modes differ.** P45_06's down- and up-casts agree closely enough that a fit through all its bottles is
sound, and the homogeneous-layer check moves it by less than its own uncertainty. Its calibration was refitted on
every run (`fit`), so any upstream change moved it: the 11 Dec 2026 reprocess (new Section start, full 1 s record)
gave 0.880 / -0.50 against 0.886 / -0.59, which moved every `no3_qc` by new = 1.0071 x old - 0.109 uM. That fit is
now adopted, so the calibration changes only when it is restated. Its gain rests mostly on the 4 bottles above 8 uM. The two cruises therefore use different bottle selections: all clean bottles on P45_06, the homogeneous layer on P45_07. On P45_06 the homogeneous fit has too few bottles above 2 uM (5 of 14) to fix the gain well; its gain, 0.854, is 3.0% below the adopted 0.880, which lies inside its 95% interval (0.753 to 0.954) but above its leave-one-out range (0.834 to 0.874). Stating it instead would raise P45_06's `no3_qc` by 0.18 uM at a SUNA reading of -0.5 uM, 0.37 uM at 5 uM and 0.67 uM (4.2%) at 13.5 uM, against a fit residual of 0.92 uM. On P45_07 the up-casts read up to
16 uM above the down-casts in the nitracline, so a depth-matched fit through all bottles mixes lag into the gain;
its calibration is stated instead, and supported by step02b and by P45_06 (same SUNA).

### Chlorophyll fluorescence (step07, `.cnv value = offset + gain x extracted chl-a`)

| | P45_06 | P45_07 |
|---|---|---|
| Fit (daylight NPQ rule, the adopted fit) | gain 1.123 (95% CI 0.695 to 1.550), offset -0.002, R2 0.671, n 15 | gain 0.515 (0.454 to 0.576), offset +0.189, R2 0.945, n 18 |
| RMSE against bottles, `.cnv` value to calibrated | 0.217 to 0.186 mg/m3 | 0.620 to 0.258 mg/m3 |
| NPQ-flagged points kept (step07_noremoval) | gain 1.168, R2 0.713, n 17 | |
| PAR rule instead (PAR at least 100 umol photons m-2 s-1 at the bottle) | 5 bottles change; gain 1.031 (0.501 to 1.561), R2 0.652, n 12 | 2 bottles change; gain 0.509 (0.454 to 0.563), R2 0.960, n 16 |
| Highest bottle in the fit (`chl_cal_max`) | 1.2 mg/m3 | 3.63 mg/m3 |
| Kept down-cast scans above it | 2 of 7060 (cast 08) | 215 of 11249 |
| Gridded bins above it (step08) | 0 of 931 | 38 of 1431 |
| Fluorometer data | all 11 casts | casts 01 to 12; none from cast 13 (section 4) |

### Gridding (step08)

| | P45_06 | P45_07 |
|---|---|---|
| Nitrate bins where down- and up-cast differ by more than 2 uM | 176 of 582 assessed (30%) | 1029 of 2480 (41%) |
| NPQ risk bins: daylight rule, PAR rule; bins agreeing | 42, 136; 811 of 931 (87%) | 184, 248; 2785 of 2945 (95%) |

### CTD temperature alignment and Cell Thermal Mass (P45_06 to P45_08, Dec 2026)

**What was tested.** The thermal-mass error and a temperature lag both make salinity depend on which way the CTD
is moving, so in the thermocline down-cast and up-cast salinity at the same temperature should agree once both
are corrected. `tools/ctm_scan.py` rebuilds Align CTD and Cell Thermal Mass in Python from each cast's Filter
file (`suncat.sbe.emulate`), computes salinity for each setting, and scores it by the median over casts of the
thermocline down minus up difference (`suncat.qc.downup`: 1 s bins, legs matched on a 0.05 degC temperature
grid, thermocline where the down-cast |dT/dp| > 0.1 degC/dbar, Loop Edit's flagged scans left out). Negative
means too much correction or too little temperature advance.

**The rebuild reproduces Sea-Bird.** Against SBE Data Processing 7.26.7's own files for all 52 casts: aligned
temperature to the printed digit (0.5 s exactly; 0.575 s to 5e-5 degC, so Sea-Bird interpolates a fractional
advance), corrected conductivity to 5e-7 S/m at 0.03 / 7, 0.04 / 8 and 0.015 / 9, and PSS-78 salinity to the
printed 5e-5 PSU below 3 dbar. The exception is the last two or three scans of each record, out of the water
after the cast, where Align has no temperature to give.

**Result** (thermocline down minus up salinity, PSU, median over the 52 casts; |dS| is the median of each
cast's mean absolute difference):

| Setting | \|dS\| | Signed |
|---|---|---|
| Temperature +0.5 s, no thermal-mass correction | 0.0089 | +0.0034 |
| +0.5 s, alpha 0.03, 1/beta 7 (products until Dec 2026) | 0.0350 | -0.0334 |
| +0.5 s, alpha 0.04, 1/beta 8 (the manual's typical value for a 19plus V2) | 0.0534 | -0.0508 |
| **+0.575 s, alpha 0.015, 1/beta 9 (adopted)** | **0.0054** | **+0.0005** |

The adopted setting has a smaller |dS| than the old products' in 50 of 52 casts (Wilcoxon signed rank
p = 7e-9). Resampling the casts 1000 times, the best setting fell between 0.55 and 0.60 s (median 0.575),
alpha 0.010 to 0.020 (median 0.015) and 1/beta 6 to 12 s (median 9), with alpha x (1/beta) 0.12 to 0.165 s
(median 0.135; 0.21 s for 0.03 / 7, 0.32 s for 0.04 / 8). Settings within 0.001 PSU of the best span 0.55 to
0.60 s and alpha 0.010 to 0.035 with 1/beta adjusting: the data fix the product, not alpha and 1/beta apart.
Each cruise on its own picks the same region. At the old 0.5 s advance the best correction is almost none
(alpha 0 to 0.005); the thermocline mismatch came mostly from temperature lagging conductivity by about 0.075 s
more than the 0.5 s advance allowed, which the old corrections then made worse.

**Sea-Bird's own processing at the adopted setting** (a sandbox reprocess, `tools/ctm_downup.py` on the 1 s
files, which keep Loop Edit's flagged scans):

| | Old products: signed, \|dS\| | Adopted: signed, \|dS\| | Casts with smaller \|dS\| | Wilcoxon p |
|---|---|---|---|---|
| P45_06 | -0.0390, 0.0395 | +0.0005, 0.0063 | 10 of 11 | 0.002 |
| P45_07 | -0.0335, 0.0338 | +0.0009, 0.0053 | 30 of 31 | 7e-8 |
| P45_08 | -0.0271, 0.0291 | +0.0003, 0.0044 | 9 of 10 | 0.06 |

Three casts stood out in the earlier comparisons: P45_06 cast 04, P45_07 cast 31 and P45_08 cast 09, whose legs
differed by +0.09 to +1.4 PSU under both old settings, far more than any alignment or thermal-mass effect. Either
the two legs sampled different water there or one leg has a fault; that is a separate question, and their CTD
values at the bottle stops (taken on the up-cast) deserve a look. Medians keep them from moving the result.

**How far the products move** (`tools/ctm_effect.py`, 1 dbar down-casts, adopted minus old):

| | Salinity: median \|d\|, 95th, max | Mean signed | Strong-gradient median \|d\| | Temperature max \|d\| | Sigma-theta max \|d\| |
|---|---|---|---|---|---|
| P45_06 | 0.0037, 0.028, 0.048 | +0.0081 | 0.017 | 0.039 degC | 0.048 |
| P45_07 | 0.0029, 0.017, 0.061 | +0.0049 | 0.014 | 0.057 degC | 0.063 |
| P45_08 | 0.0054, 0.022, 0.053 | +0.0073 | 0.012 | 0.048 degC | 0.054 |

Salinity rises in 99 to 100% of bins, most where the temperature gradient is strongest (rank correlation of
|dS| with |dT/dp| 0.91 to 0.96), at 20 to 50 dbar (0 to 20 dbar on P45_07). Temperature moves because the extra
0.075 s of advance shifts it in depth by a few centimetres (6 cm at 0.8 m/s); in a 0.5 degC/m thermocline that is
about 0.03 to 0.04 degC.

**Limits.**
- The values were tuned and scored on the same casts; three cruises choosing the same region on their own
  makes that less of a worry, but P45_09 (April 2027) is the first test on data they were not tuned on.
- The test fixes temperature's timing relative to conductivity, not either one's relative to pressure. Putting
  the extra 0.075 s on temperature assumes the thermistor is the slower sensor; holding conductivity back
  instead would give the same salinity agreement and leave temperature as it was.
- It assumes the up-cast is as good a reference as the down-cast. The leftover at the adopted setting
  (+0.0005 PSU signed) says there is no large difference between them in the thermocline.
- An earlier comparison in Dec 2026 tried 0.04 / 8 with the 0.5 s advance (as the manual's typical value) before
  this test: it lowered thermocline salinity by up to 0.02 PSU and widened the down/up gap in 49 of 52 casts, so it
  was not adopted.

## 3. Processing reproducibility (tests, run in CI)

- The pytest suite (245 passed and 1 skipped on a machine with the cruise data, Nov 2026) covers the `.cnv` reader,
  sectioning, the seawater functions against published reference values, bottle pairing and stop detection, the
  SUNA spectral QC (surface breaks, per-cast windows), water entry, the homogeneous-layer calibration, the gridder
  (down/up check, chlorophyll above range, NPQ by PAR) and the data-level layout. GitHub Actions runs it on Python
  3.10 to 3.12 on every push.
- `tests/test_baseline_products.py` compares the L2 products with a frozen copy (`tools/make_baseline.py`,
  git-ignored), so a change that moves a number is seen before it reaches data.
- The stage-change audit (`step00d`) rebuilds the SBE chain and confirms every physical stage from DatCnv
  through Derive matches the stored products to a maximum absolute difference of 0.0, with the Section step
  byte-for-byte identical to step01.
- The `test_loopedit_*` scripts are local Sea-Bird integration diagnostics; they need the SBE software and are
  skipped in CI.

## 4. Limitations (stated plainly)

**Nitrate**

- **P45_06 bottle depths are targets.** Its Niskins were fired on the up-cast while the rosette was moving, with no
  auto-fire log, so each depth is the sample sheet's target, not where the bottle closed; the CTD record shows no
  hold at any of them. A depth error matters only where nitrate changes with depth: the homogeneous-layer fit,
  which uses only bottles where the down- and up-cast SUNA agree within 2 uM (at least 3 clean frames on each leg),
  gives gain 0.862 and offset -0.52 (13 bottles, 4 above 2 uM), against 0.886 and -0.59 from all 27, so the error
  does not move the calibration measurably; it adds scatter at the nitracline. A few near-surface samples may come
  from a separate hand-deployed Niskin; the mixed-layer bottles all read 0 to 0.07 uM, so that changes no
  comparison there.
- **P45_07's homogeneous-layer test was run on the clock error (corrected Dec 2026).** On the logged times its
  up-casts read up to 16 uM above its down-casts in the nitracline, which was read as water held in the optical
  path. With the 16 s clock error corrected (step02_suna_colocation's clock-corrected columns), |down - up| at the
  49 bottle depths with both legs fell from a median 9.16 to 1.52 uM (smaller at 48 of 49), and 24 bottles pass the
  test (13 above 2 uM): gain 0.880 (95% CI 0.821 to 0.939), offset -0.04 (-0.55 to +0.47). Both include the stated
  0.89 / -0.39; the corrected nitrate differs by 0.4 uM near 0 and 0.2 uM at 15 uM. The new fit has been the stated
  calibration since Dec 2026. The rest of this paragraph describes the fit on the logged times. Only 6 of its 61
  bottles passed the homogeneous-layer test then, and only 2 of those are above 2 uM: cast 08 and cast 15, both near
  16 uM, which alone imply gains of 0.89 and 1.03. The stated 0.89 / -0.39 is that fit without cast 15 (5 bottles);
  with it the fit is 0.957 / -0.53. The 0.89 is supported instead by step02b's fits to 52 bottles (lag-free 0.878,
  95% CI 0.814 to 0.941; lag-corrected 0.908, 0.843 to 0.974; down-cast only 0.837, 0.764 to 0.909) and by P45_06
  (same SUNA, 0.862 to 0.886). Cast 30's 79 m bottle is flagged: 12.8 uM where the SUNA reads about 17.4 uM in
  uniform water and station P3 at 80 m has 18.1, close to the same cast's 30 m bottle (12.4), so probably water
  from about 30 m.
- **What the clock explains, per cruise (step02c, Dec 2026).** The same profiles as logged and clock-corrected,
  2 dbar bins, onboard scale. P45_07 (-16 s): bins with the legs more than 2 uM apart 69% to 36%; median mismatch in
  stratified bins (|gradient| at least 0.5 uM/m) 8.33 to 4.41 uM; lower on 26 of 28 casts (exact sign test
  p = 3e-6). P45_06 (-5 s, assumed): 36% to 21%; 5.44 to 3.69 uM; lower on 7 of 8 casts (p = 0.07). The legs still
  sit 4.8 m (P45_07) and 4.0 m (P45_06) apart, an equivalent delay of about 5 s, against step02b's tau of 5.9 s and
  7.2 s. Whether that response is a time constant or flushing per metre is undetermined on P45_06 and P45_07: their
  casts were lowered at speeds spanning a factor of 1.6, the same factor by which the two models differ. P45_08
  (-6.5 s, from water entry; its clock was synchronised to the PC, but the CTD keeps the SBE 19plus's own time):
  32% to 18%; 6.87 to 3.90 uM; lower on 5 of 5 casts (p = 0.06); legs 5.0 to 3.4 m apart; tau 4.9 s over 10 casts
  (90% interval 1.5 to 7.4 s), 6.5 s on the 6 casts with a nitracline. Its speeds span only a factor of 1.2. P45_06's clock-corrected homogeneous-layer fit, 0.854 / -0.65 (14 bottles), is
  3.0% below its adopted 0.880 in gain (3.6% below the 0.886 stated before 11 Dec); |down - up| at its bottles fell from a median 1.04 to 0.72 uM (smaller at 18
  of 23, larger at 4; sign test p = 0.004). Its calibration stays the all-bottle fit, adopted on 11 Dec 2026 (0.880 / -0.50; see the table above).
- **The field gain disagrees with the factory check (open).** Sea-Bird's saltwater verification of the SUNA
  (20 Aug 2025) read -0.03 uM in pure water, 1.79 uM in nitrate-free seawater and 41.83 uM in a 40 uM standard: a
  gain of (41.83 - 1.79) / 40 = 1.00. Against the bottles the SUNA reads 0.85 to 0.89 on both cruises, about 11%
  low. Possible causes, not yet separated: the bottle analysis reading high, the onboard algorithm's fixed
  temperature and salinity, or the onboard nitrate having been computed with `SNA2503E.cal` rather than the
  verified `SNA2503C.cal`. Whether the lab analysis was run against a certified reference material is being
  checked. The bottle-corrected product is on the lab's scale either way.
- **The gridded nitrate is the down-cast, and the down-cast lags in the nitracline.** step08 compares the two
  legs at every 1 m bin (`nitrate_updown_uM`, flagged in `nitrate_hyst_flag` where they differ by more than
  2 uM). On P45_07 1042 of 2480 assessed bins are flagged (42%; 1029, 41.5%, under the old 0.89 gain, which already
  had the clock applied, since step02's merge reads `suna_time_offsets.csv`), on P45_06 176 of 582 (30%, not rerun),
  almost all in the nitracline (about 8 to 40 dbar on P45_07's shelf casts). The slow casts are among the most
  flagged (P45_06 casts 07 and 05: 91% and 71%; P45_07 casts 01, 10, 14 and 09: 60 to 78%), but casts with an ordinary response
  are flagged too wherever the nitracline is sharp (P45_07 cast 12: 74%): with a 1 uM per metre gradient and the
  package at 0.5 to 1 m/s, a 6 s response already puts the legs several uM apart. Where nitrate rises with depth
  and the lag is first-order, a flagged bin's down-cast value reads low by about half the difference; on the slow
  casts the split is less certain. The bottles are the nitracline of record. step02c's 36% for P45_07 (2 dbar bins,
  onboard scale) and step08's 42% (1 dbar bins, calibrated, so the 2 uM threshold is 1.76 uM on the onboard scale)
  count the same mismatch on different bins.
- **Surface breaks (an observation, three casts).** step01 finds three casts where the package
  came back to the surface for 151 to 202 s inside the CTD's wet interval: P45_07 casts 14 and 20, P45_06 cast 07.
  Two of them are among the slow casts (P45_07 cast 14; P45_06 cast 07; P45_06 cast 05, also slow, had no break),
  and cast 20 was not. Taking the SUNA out of the
  water and back in mid-cast could leave air or surface water in the open path, but three casts cannot show that.
- **Section cut the top of many down-casts (found Dec 2026; fixed, all three cruises rerun 11 Dec 2026).**
  The old start walked back from the deepest scan while the package kept descending and, if that covered under
  5 s or 10 dbar, fell back to the 8 dbar crossing. Per cast (L1/CTD/Section against the full record): P45_06 9 of
  11 casts start at 7.9 to 8.0 dbar (the other two at 1.7 and 1.9); P45_07 14 of 31 at 7.8 to 8.0, three shallow
  casts (24 to 26) at the 5 dbar floor, which took the record's first 5 dbar crossing, on the way down to the soak,
  so their sections held the soak and the return (Loop Edit flagged 75 to 84% of their down-cast scans), cast 06 at
  114.7 of 130.5 dbar, the rest at 1.2 to 1.9; P45_08 4 of 10 at 7.8 to
  8.0, cast 01 at 72.8 of 88.7, the rest at 0.7 to 1.2. The starts near 1 dbar show the package does descend from
  near the surface, so the cut depths are lost good data. P45_07's three near-surface bottles with no SUNA frame
  within 2 m (4.91, 4.31 and 4.49 m) are on casts 02, 07 and 23, all starting at 8 dbar. The new start
  (`suncat.section.final_descent_start`) is tested on planted casts with a soak and return, a mid-descent pause,
  a bottom stall, heave, a mid-water loop, no soak, a soak with no return and a shallow cast with a soak. The dry run
  (`tools/section_onset_dryrun.py`) reproduces every current Section start with the old rule (52 casts, P45_06 to
  P45_08); the casts that started near 8 dbar or mid-water start at 0.6 to 4.6 dbar with the new rule; P45_06 cast 05 descended to 64 dbar, came back
  near the surface and descended again, and its section is the second descent. After the rerun the regained depths
  agree down against up about as well as the 10 dbar below the old start (`tools/near_surface_legs_check.py`):
  the regained band's median |down - up| per 1 dbar bin is the larger on 18 of 32 casts for temperature and 15 of 32
  for salinity (per-cruise sign tests p 0.51 to 1). The comparison leans against the regained band, which is shallower
  and usually in stronger gradients. Against the products before it (P45_06, `tools/compare_products.py`), the
  Sea-Bird stages to Filter are identical; Section, Loop Edit and Derive gain 1853 scans at the top, lose 5, and
  differ in no shared value but one Loop Edit flag on cast 01's new first scan.
- **The top 2 dbar need no flag (Dec 2026).** `tools/near_surface_legs_check.py` compares down against up per
  1 dbar bin. Across the 42 casts with a top bin (0 to 2 dbar; P45_08 cast 09 left out, below), the top bin
  disagrees more than the cast's reference band (the 10 dbar below the old Section start) on 10 of 42 casts for
  temperature (exact sign test p = 0.001; median |down - up| 0.043 against 0.083 degC) and 13 of 42 for salinity
  (p = 0.020; 0.005 against 0.016 PSU): the surface layer agrees better, probably because it is well mixed and the
  reference band sits in gradients. The top band is usually one bin against ten, and down and up are minutes
  apart, so this is observational. Exceptions: on P45_07 casts 03, 07, 08, 15, 16 and 17 the top-bin salinity
  disagreement exceeds three times the cast's reference (0.03 to 0.36 PSU; largest on casts 16 and 17); those top
  bins are less certain, and are not blanked.
- **P45_08 cast 09 touched the seafloor (blanked from 70.5 dbar).** The cast went to the bottom at about 71 dbar
  (its maximum depth was set too deep). In the deepest down-cast bin (71.7 dbar) salinity reads 33.99 PSU against
  35.75 to 35.80 above it, sigma-t 24.47 against 25.82 to 25.86, fluorescence 0.83 against 0.21 to 0.24 mg/m3 and
  PAR 0.25 against 0.72 to 0.96; the bin above (71.0 dbar) already reads 0.05 PSU lower and its beam attenuation rises
  (0.255 to 0.293 1/m), so both are blanked (`metadata/ctd_bad_bins.csv`, `all`, 70.5 to 80 dbar). Down against up,
  its salinity differs by a median 1.36 PSU in the reference band (the other P45_08 casts at most 0.058) while its
  temperature agrees (0.13 degC): consistent with sediment held in the conductivity cell after contact, so the
  up-cast is the bad leg. That rests on the down-cast lying within the other P45_08 profiles above 70 dbar
  (overlay figure), not on a direct check of the up-cast. Its `.afm` held no usable firings, so no bottle depends on
  the up-cast.
- **Onboard nitrate, not re-derived.** The onboard nitrate was computed with `SNA2503E.cal`, which is not in hand.
  The bottle correction absorbs the mean temperature and salinity bias, so the corrected product is usable, but a
  Sakamoto TCSS re-derivation is deferred until that file is retrieved.

**Chlorophyll**

- **The `.cnv` fluorescence is not on the factory scale, and its gain differs 2.2-fold between cruises.** The ECO
  V2 sent Legacy (ECO Classic) counts (it reaches exactly 4130 counts, the Legacy full range, on P45_07), whose
  coefficients come from the sensor's `GetCC`, while the `.xmlcon` holds the characterization sheet's
  (`docs/PROCESSING_PARAMETERS.md`). The same sensor under the same `.xmlcon` gives gain 1.12 on P45_06 and 0.515
  on P45_07. A Legacy range changed between the cruises would do this; so could a different phytoplankton
  community. Without the `GetCC` records the two cannot be separated. Each cruise's bottle calibration stands on
  its own, but the gains are comparable neither with each other nor with the factory calibration (Roesler et al.
  2017 found factory values about 2 times extracted chlorophyll globally).
- **On P45_06 the upper-layer bottles read low against the deeper ones (unexplained).** Among the bottles in the
  fit, the sensor reads 0.21 to 0.65 times the bottle value at 20 to 25 m and 0.87 to 1.96 times at 30 to 55 m
  (cast 08 at 20 m: 0.044 against 0.16 mg/m3). Quenching under bright light explains part at most: the PAR rule
  drops four of these bottles (PAR 104 to 144), but casts 01, 02 and 10 read low at 20 to 25 m with less light, and
  cast 01's 5 m bottle reads 0.2 times the bottle with PAR at 0. Lower fluorescence per unit chlorophyll in the
  upper-layer community, or bottle-depth error in a steep gradient (the depths are targets), would also do it. The
  single line mostly joins the two groups, so it probably under-corrects the upper layer.
- **NPQ: the daylight rule is kept.** In the profiles the two rules disagree (P45_07: PAR at least 100 reaches 15
  to 30 dbar on bright casts, below the daylight rule's 10 dbar, and never on dim casts 02, 04, 05, 07, 12, 13 and
  26). For the bottles it barely matters: the PAR rule moves P45_07's gain from 0.515 to 0.509, and P45_06's from
  1.123 to 1.031 with confidence intervals that overlap almost entirely and no gain in R2. step08 carries both
  flags per bin (`chl_npq_risk`, `chl_npq_risk_par`).
- **P45_07 lost the ECO from cast 13.** From cast 13 to 31 both ECO channels read exactly 0 counts: the CTD
  received nothing from the ECO, so 19 casts have no chlorophyll and the bottles of 12 of them cannot enter the fit.
- **P45_08 lost the ECO on casts 01 to 07, and had it back from cast 08.** Casts 01 to 07 read the same constant
  as P45_07's dead casts (-0.3966 mg/m3, the calibration's value for 0 counts). On board the cause was found to be
  mismatched baud rates; after it was fixed and the ECO reseated on the rosette, casts 08 to 11 recorded normally
  (DCM at 44.7 to 50.7 m). step05 reports no DCM on the dead casts (Dec 2026).
- **The third ECO channel is not used.** `flECO-AFL1` is most likely the 435 nm chlorophyll channel, entered in the
  `.xmlcon` with a placeholder scale (10) and dark count (55). With particles (beam attenuation) held fixed, it
  follows the 470 nm chlorophyll on all 11 P45_06 casts (median partial rank correlation 0.60, against 0.14 for beam
  attenuation with chlorophyll held fixed) and on 7 of the 11 P45_07 casts with a usable record
  (`tools/inspect_eco_channels.py`). It sometimes reads below the Legacy dark level of 50 counts (down to 20),
  which is unexplained.
- **Above the calibration's range.** Where the corrected value exceeds the highest bottle in the fit
  (`chl_above_cal`), the line is extrapolated; on P45_07 that is 215 kept down-cast scans and 38 gridded bins.
- **Fluorescence is a proxy.** The ECO measures in-vivo chlorophyll fluorescence, not the pigment; the reference
  is extracted fluorometric chlorophyll, not HPLC, and can read high with chlorophyll b or phaeopigments present
  (Welschmeyer 1994).

**Oxygen**

- The SBE 43 has no Winkler calibration yet (the oxygen path in step07 is dormant), and its alignment (+5 s) is
  provisional until it has one.
