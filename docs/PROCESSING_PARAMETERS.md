# Processing parameters: a record of what the pipeline actually does

**Purpose.** The executable configuration lives in the Sea-Bird PSA files, and those are
**not** tracked in git (they are environment-specific; see `README.md`). This file is the
tracked, human- and machine-readable record of every processing parameter, so the repo
still fully specifies how the data were processed even when the `psa/` folder is absent
from a clone. If you change a PSA, update the matching value here in the same commit.

Cruise: P45_06 / P45_07 - Instrument: SBE 19plus V2, config `19-8460.xmlcon` -
Software: SBE Data Processing v7.26.7.

---

## Chain

```
DatCnv → Filter → Align CTD → Cell Thermal Mass → Section (python) → Loop Edit → Derive → Bin Average
```

`APPLY_WILDEDIT = False`, `APPLY_FILTER = True`, `APPLY_CELLTM = True`, `APPLY_SECTION = True`.
`APPLY_BOTTLES` is per cruise (False for P45_06, which has no `.afm`: its Niskins were fired on the move without the
auto-fire log; True for P45_07 and later cruises with `.afm`).

## Instrument configuration (`19-8460.xmlcon`, both cruises)

The SBE 19plus V2 (S/N 8460) runs in profiling mode at 4 Hz with three external voltage channels (indices 3 to 5) and a
WET Labs RS-232 serial sensor that supplies three channels (indices 6 to 8). Each sensor's calibration is the one in the `.xmlcon`; the table says which `.cnv` column it becomes.

| `.xmlcon` sensor index | Sensor | Serial | Calibration in the `.xmlcon` | `.cnv` column |
|---|---|---|---|---|
| 0, 1 | temperature, conductivity | 8460 | 03-Aug-25 | `tv290C`, `c0S/m` |
| 2 | strain-gauge pressure | 8460 | 04-Sep-25 | `prdM` |
| 3 | SBE 43 dissolved oxygen | 4704 | 08-Jul-25 (Sea-Bird 2007 equation) | `sbeox0V`, `sbeox0Mm/L`, `sbox0Mm/Kg` |
| 4 | Satlantic log PAR | 2419 | 28 Jul 2025 | `par/sat/log` |
| 5 | WET Labs C-Star, 25 cm path | 2655 | 10 Sep 2025 | `CStarAt0` |
| 6 (serial) | ECO V2 chlorophyll, 470 nm excitation | 10043 | scale 7.345e-3, dark 54 (sheet of 8 Sep 2025) | `flECO-AFL` |
| 7 (serial) | ECO V2 backscatter, 700 nm | 10043 | scale 1.676e-6, dark 55 (beta sheet) | not exported |
| 8 (serial) | ECO V2, most likely chlorophyll at 435 nm excitation | 10043 | scale 10, dark 55: a placeholder, no sheet has it | `flECO-AFL1` (not used) |

**The ECO V2 sent Legacy (ECO Classic) counts.** On P45_07 channel 1 reaches exactly 4130 counts on casts 07 and 11
and channel 3 on casts 07 and 10: the full range of the ECO V2's Legacy output (ECO V2 manual, appendix A.3). In Legacy
mode the dark count is 50 and the scale factors are the ones the sensor's `GetCC` command reports for the Legacy
range set; the `.xmlcon` holds the characterization sheet's instead. The bottle calibration (step07) absorbs any
linear difference, so the calibrated chlorophyll stands, but the `.cnv` fluorescence cannot be taken as the factory scale.
Record `GetCC` whenever Legacy mode is entered or its range changed, and enter those coefficients in the `.xmlcon`.

The SBE 55 ECO water sampler that fires the Niskins is not in the `.xmlcon`; on P45_07 it wrote an `.afm` per cast.

## Per-module parameters

| Stage | PSA | Parameters |
|-------|-----|------------|
| DatCnv | `01_datcnv.psa` | Output vars (as named in the `.cnv`): `timeS`, `prdM` (strain-gauge pressure), `tv290C` (ITS-90), `c0S/m`, `flECO-AFL` and `flECO-AFL1` (ECO channels 1 and 3, see below), `CStarAt0`, `par/sat/log`, `sbeox0V`, `sbeox0Mm/L`. The ECO's channel 2 (700 nm backscatter, `TurbidityMeter` in the `.xmlcon`) is not selected, so it is in the `.hex` but in no `.cnv`. **O2: Tau correction OFF, hysteresis ON, window 2 s.** Descent-rate window 2 s. Nominal lat/lon 5 / 0. Full cast (down+up), no binning. |
| Filter | `05_filter.psa` | Low-pass A = **1.0 s** on **pressure**; Low-pass B = **0.5 s** on **temperature** and **conductivity**. All other channels: no filter. |
| Align CTD | `02_alignctd.psa` | Temperature **+0.575 s**; conductivity **0 s**; SBE 43 oxygen **+5 s**. Temperature was +0.5 s (Sea-Bird's typical value for the 19plus V2) until Dec 2026; see the decision below. Sea-Bird interpolates a fractional advance between scans. |
| Cell Thermal Mass | `04_celltm.psa` | alpha (thermal anomaly amplitude) **0.015**; 1/beta (time constant) **9.0** s. Was 0.03 / 7.0 (Sea-Bird defaults) until Dec 2026; see the decision below. |
| Section | *(none: Python)* | Motion-based descent onset; remove leading surface soak + equilibration dip, keep downcast + upcast. Onset threshold 0.10 db over ~1 s; surface-skip 8 db; degeneracy fallback to surface crossing. CRLF preserved; `# nvalues` updated. |
| Loop Edit | `06a_loopedit_percentmean.psa` (default) | **Percent of mean speed**, window **3 s**, **20 %**, minimum velocity **0.10 m/s**, surface soak removal **off**, exclude scans marked bad **on**. |
| Loop Edit (alt) | `06b_loopedit_fixedmin.psa` | **Fixed minimum velocity 0.10 m/s** (rough-weather alternative), otherwise as above. |
| Derive | `07_derive.psa` | `sal00` (practical salinity), `sigma-é00` (sigma-theta), `depSM` (depth, salt water), `potemp090C`, `sbox0Mm/Kg` (oxygen per kg); `svCM` (sound velocity) on P45_06 only. |
| Bin Average (science) | `08b_binavg_1m_down.psa` | 1 dbar **pressure** bins (`binavg_bintype = decibars`; step08's gridder requires it), **downcast only** (exclude scans marked bad → upcast dropped via Loop Edit flags). Each bin holds the **mean of its scans at their mean pressure**, as Bin Average writes it, with no interpolation to the bin centre; the readable and combined tables carry that mean pressure, and step08's grid keys on the whole-number bin with the mean in `ctd_pressure_db`. P45_07 and P45_08 were always so. P45_06's 1 m files of 26 Sep 2026 instead held values interpolated to the exact centre (pressure 2.000, 3.000, ...; depth 1.989, 2.983, ...), with the same Bin Average settings in their header and the same PSA; what did it is not in the code or history. Its 11 Dec 2026 rerun uses the means: values move by what 0.0 to 0.3 dbar of the profile is worth (up to 0.03 to 0.05 degC in the thermocline, about zero in mixed layers). |
| Bin Average (SUNA) | `08d_binavg_1s_full.psa` | 1 s time bins, **full cast** (for SUNA time-matching), exclude scans marked bad **off**, minimum scans per bin **1**: every second is kept, holds and bottle stops included, because the SUNA merge and step03 take each frame's temperature, salinity and pressure from the nearest second. P45_06's 1 s files of Sep 2026 were made so; its Dec 2026 rerun found the PSA set to exclude bad scans with 2 scans per bin, which left holes across moving stretches (`tools/check_sbe_settings.py` reports the setting per file). The bins start at the file's first scan, so moving the Section start by a fraction of a second shifts every 1 s bin by that fraction (11 Dec 2026: casts whose start moved by whole seconds kept identical shared bins, the others shifted by 0.25 to 0.75 s); the SUNA merge moves with them. |

## Bottle mode (APPLY_BOTTLES = True)

- DatCnv uses `01_datcnv_bottles.psa` (auto-derived from `01_datcnv.psa`; **CreateFile = 2** =
  "Create both data and bottle file"; **ScanRangeSource = 0** = Auto-Fire Module `.afm`). It
  produces `<cast>.cnv` and `<cast>.ros`. The file self-heals if a stale `CreateFile != 2` is found.
- `.afm` staged beside the `.hex` by matching basename. Casts with no `.afm` fall back to the
  profile PSA automatically (`.cnv` only).
- Bottle Summary (`10_bottlesum.psa`) → `L2/CTD/Bottle/<cast>.btl`. Averaged variables: pressure,
  temperature, conductivity, SBE 43 oxygen (mean + std per bottle firing). Salinity is deliberately
  **not** in the PSA; it is computed downstream (next line) from the averaged C, T, P.
- `build_bottle_nitrate_table.py` parses the `.btl` files (columns read from the `Bottle ... Date`
  title row) into `<CRUISE>_bottle_ctd.csv`. With no `LAB_FILE` it also writes
  `<CRUISE>_lab_nitrate_TEMPLATE.csv`, pre-keyed with every bottle so the lab fills only `nitrate_uM`.
  With a filled `LAB_FILE` (joined on `cast_id` + `bottle_no`) it writes the step03
  `<CRUISE>_bottle_nitrate.csv` plus an `_UNMATCHED.csv` for bottles/lab rows that did not pair.
  If the `.btl` has no salinity column it computes practical salinity (PSS-78) from the averaged
  conductivity/temperature/pressure via `ctd_lib`, tagging each row `salinity_source` = `btl` or `computed`.

## Runtime / safety

- `RUN_SBE_COMMANDS`: dry run when False (writes command plan only).
- `STOP_ON_ERROR = True`: halt at first failing module (set False to process all casts and
  collect failures in `_audit/02_failed_sbe_processing_steps.csv`).
- `MODULE_TIMEOUT_SECONDS = 600`: kill a hung SBE module rather than orphan it.
- Work-folder cleanup clears read-only, retries, and falls back to a timestamped folder if locked.

## Measured effect of the Filter (P45_06, 11 casts)

Reduction in the std of the scan-to-scan change (dX/dt) after filtering:
conductivity 33 to 54 % (mean 46 %); pressure 12 to 34 % (mean 24 %); temperature ~0 %.
Source: `step00a_filter_qa.py` (`_audit/qc_filter_dpdt_summary.csv`).

---

## Measured effect of the alignment and thermal-mass settings (P45_06 to P45_08, 52 casts)

Thermocline down-cast minus up-cast salinity at the same temperature, median over casts (`tools/ctm_scan.py`):
+0.0034 PSU with no thermal-mass correction at 0.5 s, -0.033 with 0.03 / 7.0, -0.051 with 0.04 / 8.0, +0.0005 at
0.575 s with 0.015 / 9.0. Changing the products from 0.5 s, 0.03 / 7.0 to 0.575 s, 0.015 / 9.0 raises 1 dbar
salinity by 0.003 to 0.005 PSU (median per cruise), by up to 0.05 to 0.06 PSU in the sharpest thermocline bins.
Details, per-cruise numbers and limits: `docs/VALIDATION.md`.

## Open decisions (tracked, not silently defaulted)

1. **Temperature alignment and Cell Thermal Mass (decided 31 Dec 2026 by Reez; Drew and Pierre to review).**
   Temperature +0.575 s, alpha 0.015, 1/beta 9.0, tuned together on down-cast against up-cast salinity in the
   thermocline (`tools/ctm_scan.py`; `docs/VALIDATION.md`, "CTD temperature alignment and Cell Thermal Mass").
   Sea-Bird's typical values overcorrected on this CTD: with the old 0.5 s advance, 0.03 / 7.0 left the down-cast
   0.033 PSU fresher than the up-cast (median over 52 casts) and 0.04 / 8.0, the manual's typical value for a
   19plus V2, 0.051; the tuned values leave 0.0005. The data fix temperature's timing relative to conductivity,
   not where both sit relative to pressure: putting the extra 0.075 s on temperature (rather than holding
   conductivity back by 0.075 s) assumes the thermistor is the slower sensor. That choice moves temperature in
   the 1 dbar down-casts by up to 0.04 to 0.06 degC in the sharpest thermocline bins; the other one would leave
   temperature as it was. The data fix alpha x (1/beta) (0.12 to 0.165 s), not the two apart: 0.020 / 6 scores
   as well as 0.015 / 9. P45_09 is the first cruise these values were not tuned on: run `tools/ctm_scan.py` on it.
2. **Oxygen alignment.** Held at +5 s (mid-range); the swept optimum was inconclusive. Final O2
   alignment defers to bottle-O2 calibration, so the O2 product is provisional.
3. **Nitrate calibration coverage.** Zheng (2024) targets ~50 bottles spanning low/mid/high nitrate.
   A single cruise with few bottles is statistically under-constrained; step03 warns. **Label the
   `no3_qc` product provisional** until a cruise has adequate bottle coverage.
4. **Wild Edit / despiking.** Left out of the chain; the T + C low-pass Filter handles the spiking
   that matters for salinity. Revisit only if a specific cast needs it.

## Tests

`tests/test_ctd_lib.py` (run `pytest`) covers the core parsers and seawater functions in
`ctd_lib.py`: `.cnv` parsing, the Section step (row removal + CRLF preservation), PSS-78 salinity,
potential temperature, and pressure→depth, against published reference values.
