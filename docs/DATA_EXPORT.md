# Exporting a cruise for deposit

`tools/export_dataset.py <CRUISE>` turns a cruise's L3 profiles (step08's `L3/gridded/`) into the files a data
repository expects: CF netCDF and CSV, with full variable names, units and a quality flag on every value. It writes
into `L3/export/`, which is git-ignored like all cruise products. Exporting does not decide whether a cruise may
be published: the PIs agree that, and the licence, before anything is deposited.

## The files

| File | What it holds |
|---|---|
| `<cruise>_profiles.nc` | CF-1.8 and ACDD-1.3 netCDF-3 (64-bit offset), featureType `profile`, orthogonal multidimensional array: dimensions `profile` and `PRES`, every cast on one 1 dbar pressure grid, fill (99999) where a cast has no bin. Per profile: `profile_id`, `station`, `TIME` (start of the cast), `LATITUDE`, `LONGITUDE`. |
| `<cruise>_profiles.csv` | The same values, one row per cast and bin (only bins the cast has), with the cast's station, time and position on every row, and `BAD_BIN_REASON`. |
| `<cruise>_variables.csv` | Each column's long name, CF standard name, units and notes, and the flag scheme. |

Global attributes such as title, summary, platform, creators and licence come from
`metadata/dataset_attributes.json` (copy `cruises/_TEMPLATE/metadata/dataset_attributes_TEMPLATE.json`; git-ignored,
as it names people). The tool lists the recommended ones still empty. `history` records the SUNCAT version and
git commit that made the file.

## Variables

| Name | Units | From (step08 column) |
|---|---|---|
| `PRES` | dbar | `pressure_db`, the centre of the Sea-Bird 1 dbar bin |
| `DEPTH` | m | `depSM` |
| `TEMP` | degC, ITS-90 | `tv290C` |
| `PSAL` | PSS-78 | `sal00` |
| `SIGMA_THETA` | kg m-3 | `sigma-theta00` |
| `DOXY` | umol kg-1 | `sbox0Mm/Kg` (SBE 43) |
| `NTRA` | mmol m-3 (= umol L-1) | `nitrate_uM` (SUNA, calibrated against bottles) |
| `CPHL` | mg m-3 | `chl_mg_m3` (fluorescence calibrated against extracted chlorophyll-a) |
| `NTRA_N`, `CPHL_N` | count | frames or samples averaged in the bin |
| `NTRA_DOWNUP` | mmol m-3 | up-cast minus down-cast nitrate at the bin centre (empty: not assessed) |

Each measured variable has a `<name>_QC` flag.

## Quality flags

The IODE primary-level scheme (IOC Manuals and Guides 54, Ocean Data Standards vol. 3, 2013): **1** good,
**2** not evaluated, **3** questionable, **4** bad, **9** missing. Where two rules apply the worse flag wins.

| Variable | Rule |
|---|---|
| every variable | 9 where the value is missing; 4 where `metadata/ctd_bad_bins.csv` blanked it (reason in `BAD_BIN_REASON`) |
| `PRES`, `DEPTH`, `TEMP`, `PSAL`, `SIGMA_THETA` | 1 |
| `DOXY` | 2: the SBE 43 is on its manufacturer calibration and has not been checked against Winkler titrations |
| `NTRA` | 1 on a calibration from the cruise's bottles; 2 on a provisional one (`suna_calibration.json` adopted with a source starting `PROVISIONAL`, or a1 = 1 and a0 = 0); 3 where step08's down/up check flagged the bin (legs more than 2 uM apart) or the cast's SUNA response is slow |
| `CPHL` | 1; 3 where non-photochemical quenching is possible (daytime cast, top 10 dbar) or the value is above the highest bottle the calibration was fitted to |

These rules are choices made from the pipeline's own QC, not measurements; they are set in `suncat.export` and
must change there and here together. Two judgements in them deserve a second opinion before deposit: `PSAL` is
flagged 1 without an independent bottle-salinity check (its support is the sensor calibration and the down/up
test, `docs/VALIDATION.md`), and `NTRA` is flagged 1 across the nitracline, where the SUNA's response smears the
profile and the bottles remain the nitracline of record (the variable's comment says so).

## Not included

Up-casts and the 1 s record, the bottle data (a separate bottle file is still to be written), PAR, beam
attenuation, the fluorometer's raw channels and backscatter. A cast without a position gets fill values for its
position and is listed by the tool; such a cruise is not ready to deposit.

## Checking a file

The tool prints, per variable, how many values carry each flag. To check the CF and ACDD attributes, the IOOS
compliance checker (`pip install compliance-checker`, then `compliance-checker --test=cf:1.8 --test=acdd
<file>.nc`) is the usual route; it is not a dependency of SUNCAT.
