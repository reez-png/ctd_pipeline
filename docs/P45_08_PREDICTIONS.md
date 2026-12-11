# P45_08: predictions for the bottle comparison, stated before the bottles

Written 11 Dec 2026, before any P45_08 bottle nitrate value had been received. The commit that adds this file is
the record of that: its date comes before the results, and the file is not edited above the "Results" heading
afterwards. Anything learned later goes under "Results" or in a new note, never into the predictions.

## Why

P45_06 and P45_07 calibrated the SUNA against their own bottles, so their fits say how well the pipeline describes
those cruises, not how well it predicts. P45_08 is the first cruise whose bottles can test numbers fixed in advance.

## Fixed before the bottles

| | P45_08 | Source |
|---|---|---|
| SUNA calibration file | H (reference spectrum 94% of B; P45_07 used G, 93%) | SUNA files |
| SUNA clock correction | -6.5 s (water-entry offset +6.7 s, interval +2.0 to +13.1 s, 10 casts) | `metadata/suna_time_offsets.csv`, diagnose |
| SUNA response | median tau 6.3 s, 7 casts; time constant or flushing undetermined | `tools/diagnose_suna_lag.py P45_08 --no-bottles` |
| Descent speeds | 0.48 to 0.62 m/s | same |
| Bottle firings in the `.afm` | casts 03, 04, 05, 07, 08, 11 (6 each) | `suncat.sbe.afm` |
| Bottle depths from the sampling log | casts 01, 06, 10 (no `.afm`) and 09 (no firings) | step01 notes |

## Predictions

| # | Quantity | Prediction | Counts as a miss |
|---|---|---|---|
| P1 | SUNA gain a1 | 0.88, interval 0.80 to 0.96 | a1 outside 0.80 to 0.96 |
| P2 | SUNA offset a0 | -1.0 to +0.5 umol/L (weak) | a0 outside it |
| P3 | Bottle depth offset, direction | reading the profile 2 m shallower (P45_07's D = -2.0 m, not refitted) fits the bottles better than D = 0 | LOOCV RMSE at D = -2.0 not below that at D = 0 |
| P3b | Bottle depth offset, refitted | best D from -6.0 to +3.0 m (weak) | best D above +3.0 m |
| P4 | Lag correction | no detectable gain from correcting the lag | N@0 or N@tau_cruise better than the down-cast at p < 0.05 |

**P1, gain.** P45_06's depth-matched fit gives 0.880 (26 bottles) and P45_07's adopted fit 0.88 (95% CI 0.821 to
0.939, homogeneous-layer fit). The two agree although their calibration files differ (E, with a blank 43% of B, and
G, 93%), which is why the earlier idea that the blank sets the gain was dropped. P45_08's file H is close to G. The
half-width 0.08 is P45_07's 95% half-width (0.059) widened for an unknown number of bottles and for variation
between cruises that two cruises cannot measure; the widening is a judgement, not a calculation.

**P2, offset.** P45_06 -0.50 (depth-matched fit), P45_07 -0.04 (homogeneous-layer fit). With H close to G it should
sit nearer P45_07's, but two values from two methods support only a wide range, so this is stated as weak.

**P3 and P3b, depth.** On P45_07 the bottles matched water about 2 m shallower than their recorded depth (best D
-2.0 m, 90% interval over casts -2.5 to -1.0, 50 bottles), and the LOOCV error fell from 2.09 umol/L at D = 0 to
1.43 at D = -2.0. That D was chosen on the same bottles, so P3 tests it on new ones without refitting.

P45_08's clock is the weak point. The applied correction (-6.5 s) could be wrong by -4.5 to +6.6 s (the water-entry
interval), which at 0.48 to 0.62 m/s is up to 2.8 m one way and 4.1 m the other. Which way a clock error moves D is
not settled here, so P45_07's interval is widened by 4.1 m on both sides: -6.6 to +3.1 m, cut to the scanned grid
(-6.0 to +6.0 m). P3b can therefore fail only badly; it is stated so a large surprise is on record. A P3 miss would
not say whether the bottles' geometry differs from P45_07's or the clock is off; P3 passing says the offset carried
over despite the clock.

**P4, lag correction.** On P45_07 neither correction beat the plain down-cast: N@0 better on 26 of 50 bottles
(p = 0.888), N@tau_cruise on 23 of 50 (p = 0.672), and the ranking flipped when one bottle was removed.

## When a test is inconclusive, not a miss

- Fewer than 10 bottle pairs with a clean SUNA value (step03's `MIN_BOTTLES_FOR_FIT`): all tests.
- Fewer than 3 bottles above 8 umol/L: P1 and P2 (the gain rests on the high bottles; P45_06 had 4).
- Fewer than 5 casts with bottles: no interval over casts, so P3b is reported without one.
- Best D at the edge of the grid (-6.0 or +6.0 m): P3b.

## Analysis, decided now

1. Enter Sammy's values in `cruises/P45_08/metadata/bottle_nitrate/P45_08_bottle_nitrate.csv` (from the template).
   `depth_m` comes from the `.btl` for casts 03, 04, 05, 07, 08 and 11 and from the sampling log for 01, 06, 09
   and 10. Leave `flag` empty for these: any text there drops the bottle from every fit
   (`suncat.nitrate.bottle_match`); the cast says where its depths came from.
2. P1 and P2, from step03's depth-matched fit (printed whatever the cruise's calibration mode):
   ```powershell
   python tools\run_notebook.py processing_scripts\notebook\step03_nitrate_qc.ipynb --set CRUISE_ID=P45_08 | Select-String -Pattern "Stage 3 fit|bottle match-ups"
   ```
3. P3, P3b and P4, from the diagnosis with bottles (rows D = 0.0 and D = -2.0 of the depth table, the best D and
   its interval over casts, and the paired tests):
   ```powershell
   python tools\diagnose_suna_lag.py P45_08 | Tee-Object C:\Research\Scratch\P45_08_diagnose_bottles.txt
   ```
4. Primary: all bottles. Sensitivity: the same with casts 01, 06, 09 and 10 left out (a copy of the bottle file
   without them, the full file put back afterwards). A verdict that differs between the two is reported as such.
5. Only after this: decide P45_08's calibration (adopt its own fit, as for P45_06, if P1 holds; if P1 misses, adopt
   nothing until the cause is found), then rerun from step03.

## Results

Fill in once; do not edit the sections above.

Bottle sheet received: ____ (date). Bottle pairs with a clean SUNA value: ____ (above 8 umol/L: ____). Casts: ____.

| # | Observed, all bottles | Observed, `.btl` depths only | Verdict (hit / miss / inconclusive) |
|---|---|---|---|
| P1 | a1 = | a1 = | |
| P2 | a0 = | a0 = | |
| P3 | LOOCV at D = 0: ; at D = -2.0: | | |
| P3b | best D = ; 90% over casts: | | |
| P4 | N@0 better on __ of __ (p = ); N@tau_cruise __ of __ (p = ) | | |

What it means:
