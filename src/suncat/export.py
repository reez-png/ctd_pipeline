"""A cruise's L3 profiles as a dataset to deposit: CF netCDF and CSV, every value with an IODE quality flag.

Reads the gridded 1 dbar down-cast tables (`L3/gridded/<cast>_L3_1m_down.csv`, step08) and the cast positions, and
writes, into `L3/export/` (`tools/export_dataset.py`):

- `<cruise>_profiles.nc`: CF-1.8 discrete sampling geometry, featureType profile, orthogonal multidimensional array
  (profile x PRES, every profile on the one 1 dbar grid, missing where a cast has no bin). netCDF-3 (64-bit
  offset), written with scipy, so no new dependency.
- `<cruise>_profiles.csv`: the same values as one row per cast and bin (only bins the cast has), with positions.
- `<cruise>_variables.csv`: each column's long name, CF standard name, units and notes, and the flag scheme.

Quality flags: the IODE primary scheme (IOC Manuals and Guides 54, Ocean Data Standards vol. 3, 2013):
1 good, 2 not evaluated, 3 questionable, 4 bad, 9 missing. Where two rules apply the worse flag wins
(4 over 3 over 2 over 1). The rules, set from the pipeline's own QC (docs/DATA_EXPORT.md):

| Variable | Flag |
|---|---|
| every variable | 9 where the value is missing; 4 where `metadata/ctd_bad_bins.csv` blanked it (reason in the CSV) |
| PRES, DEPTH, TEMP, PSAL, SIGMA_THETA | 1 |
| DOXY | 2: SBE 43 on its manufacturer calibration, not yet checked against Winkler titrations |
| NTRA | 1 on a bottle calibration; 2 on a provisional one; 3 where the down/up check flagged the bin (`nitrate_hyst_flag`) or the cast's SUNA response is slow (`nitrate_slow_response`) |
| CPHL | 1; 3 where quenching is possible (`chl_npq_risk`: daytime, top 10 dbar) or the value is above the highest calibration bottle (`chl_above_cal`) |

These rules are choices, not measurements; change them here and in docs/DATA_EXPORT.md together.
"""
from __future__ import annotations

import datetime as dt
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

FLAG_GOOD, FLAG_NOT_EVALUATED, FLAG_QUESTIONABLE, FLAG_BAD, FLAG_MISSING = 1, 2, 3, 4, 9
FLAG_VALUES = np.array([1, 2, 3, 4, 9], dtype="i1")
FLAG_MEANINGS = "good_data not_evaluated questionable_data bad_data missing_data"
FLAG_CONVENTION = "IODE primary level flags (IOC Manuals and Guides 54, Ocean Data Standards vol. 3, 2013)"
FILL = 99999.0
_SEVERITY = {FLAG_GOOD: 0, FLAG_NOT_EVALUATED: 1, FLAG_QUESTIONABLE: 2, FLAG_BAD: 3, FLAG_MISSING: -1}


@dataclass(frozen=True)
class Var:
    name: str
    sources: tuple
    long_name: str
    standard_name: str
    units: str
    comment: str = ""
    flagged: bool = True


VARIABLES = (
    Var("DEPTH", ("depSM",), "depth of the bin", "depth", "m",
        "Sea-Bird depSM for the bin (from pressure and latitude)"),
    Var("TEMP", ("tv290C", "t090C", "t090"), "sea water temperature", "sea_water_temperature", "degree_Celsius",
        "ITS-90; SBE 19plus V2, temperature advanced 0.575 s relative to pressure (docs/PROCESSING_PARAMETERS.md)"),
    Var("PSAL", ("sal00",), "practical salinity", "sea_water_practical_salinity", "1",
        "PSS-78; conductivity corrected for cell thermal mass (alpha 0.015, 1/beta 9 s)"),
    Var("SIGMA_THETA", ("sigma-theta00",), "potential density anomaly", "sea_water_sigma_theta", "kg m-3",
        "Sea-Bird sigma-theta, reference pressure 0 dbar"),
    Var("DOXY", ("sbox0Mm/Kg", "sbeox0Mm/Kg"), "dissolved oxygen", "moles_of_oxygen_per_unit_mass_in_sea_water", "umol kg-1",
        "SBE 43 on its manufacturer calibration, advanced 5 s (provisional); not yet checked against Winkler "
        "titrations"),
    Var("NTRA", ("nitrate_uM",), "nitrate", "mole_concentration_of_nitrate_in_sea_water", "mmol m-3",
        "SUNA V2, down-cast frames averaged onto the CTD's bins; calibrated against bottle nitrate plus nitrite "
        "(N_QC = (N - a0) / a1, Zheng et al. 2024); the SUNA's response smears the nitracline, so bottles remain "
        "the nitracline of record. mmol m-3 = umol L-1"),
    Var("CPHL", ("chl_mg_m3",), "chlorophyll-a from fluorescence", "mass_concentration_of_chlorophyll_a_in_sea_water",
        "mg m-3", "ECO fluorescence calibrated against extracted chlorophyll-a (step07); not corrected for "
        "non-photochemical quenching, which the flag marks"),
)
EXTRAS = (
    Var("NTRA_N", ("nitrate_n",), "number of SUNA frames averaged in the bin", "", "1", flagged=False),
    Var("NTRA_DOWNUP", ("nitrate_updown_uM",), "up-cast minus down-cast nitrate at the bin centre", "", "mmol m-3",
        "each leg read within 2.5 dbar of the centre from at least 3 of its own frames; empty = not assessed",
        flagged=False),
    Var("CPHL_N", ("chl_n",), "number of chlorophyll samples averaged in the bin", "", "1", flagged=False),
)


def _col(df: pd.DataFrame, names) -> str | None:
    low = {str(c).lower(): c for c in df.columns}
    for n in names:
        if n.lower() in low:
            return low[n.lower()]
    if "sigma-theta00" in names:                              # SBE's own name, if step08 did not rename it
        return next((c for c in df.columns if str(c).lower().startswith("sigma-")), None)
    return None


def _truthy(s: pd.Series) -> np.ndarray:
    """A flag column read from CSV (True/False/empty) as a bool array; empty counts as False."""
    return s.astype(str).str.strip().str.lower().isin(("true", "1", "1.0")).to_numpy()


def _worse(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    sev = np.vectorize(_SEVERITY.get)
    return np.where(sev(b) > sev(a), b, a)


def nitrate_calibration_state(cal: dict | None) -> int:
    """FLAG_GOOD for a calibration from bottles (fit, or adopted from a fit), FLAG_NOT_EVALUATED for a provisional
    or missing one (adopted with a source that says PROVISIONAL, or a1 = 1 and a0 = 0)."""
    if not cal:
        return FLAG_NOT_EVALUATED
    if cal.get("mode") == "fit":
        return FLAG_GOOD
    src = str(cal.get("source", "")).strip().upper()
    if src.startswith("PROVISIONAL") or (cal.get("a1") == 1 and cal.get("a0") == 0):
        return FLAG_NOT_EVALUATED
    return FLAG_GOOD


def flags_for(var: Var, df: pd.DataFrame, values: np.ndarray, nitrate_base: int) -> np.ndarray:
    n = len(df)
    f = np.full(n, FLAG_GOOD, dtype="i1")
    if var.name == "DOXY":
        f[:] = FLAG_NOT_EVALUATED
    if var.name == "NTRA":
        f[:] = nitrate_base
        for c in ("nitrate_hyst_flag", "nitrate_slow_response"):
            if c in df:
                f = _worse(f, np.where(_truthy(df[c]), FLAG_QUESTIONABLE, FLAG_GOOD)).astype("i1")
    if var.name == "CPHL":
        for c in ("chl_npq_risk", "chl_above_cal"):
            if c in df:
                f = _worse(f, np.where(_truthy(df[c]), FLAG_QUESTIONABLE, FLAG_GOOD)).astype("i1")
    missing = ~np.isfinite(values)
    f[missing] = FLAG_MISSING
    if "bad_bin_reason" in df:
        bad = df["bad_bin_reason"].fillna("").astype(str).str.strip().ne("").to_numpy()
        f[bad & missing] = FLAG_BAD
    return f


@dataclass
class CruiseExport:
    cruise_id: str
    table: pd.DataFrame                       # one row per cast and bin, standard names, with positions
    notes: list = field(default_factory=list)


def build(cruise_id: str, gridded_dir: Path, positions: pd.DataFrame | None = None,
          stations: dict | None = None, nitrate_cal: dict | None = None) -> CruiseExport:
    """The cruise's profiles in standard names with flags. positions: suncat.casts.read_cast_positions (index
    cast_id; lat, lon, start_utc); stations: {cast_id: station name}; nitrate_cal: suncat.suna_cal's record."""
    files = sorted(Path(gridded_dir).glob("*_L3_1m_down.csv"))
    if not files:
        raise FileNotFoundError(f"no *_L3_1m_down.csv in {gridded_dir}: run step08 first")
    notes, rows = [], []
    nbase = nitrate_calibration_state(nitrate_cal)
    if nbase == FLAG_NOT_EVALUATED:
        notes.append("nitrate calibration is provisional or missing: NTRA flagged 2 (not evaluated) at best")
    absent = set()
    for f in files:
        g = pd.read_csv(f, encoding="utf-8-sig")
        cast = str(g["cast_id"].iloc[0]) if "cast_id" in g and len(g) else f.name[: -len("_L3_1m_down.csv")]
        out = pd.DataFrame({"cruise_id": cruise_id, "cast_id": cast,
                            "PRES": pd.to_numeric(g["pressure_db"], errors="coerce").to_numpy(float)})
        for v in VARIABLES + EXTRAS:
            c = _col(g, v.sources)
            vals = pd.to_numeric(g[c], errors="coerce").to_numpy(float) if c else np.full(len(g), np.nan)
            if c is None:
                absent.add(v.name)
            out[v.name] = vals
            if v.flagged:
                out[f"{v.name}_QC"] = flags_for(v, g, vals, nbase)
        out["BAD_BIN_REASON"] = g["bad_bin_reason"].fillna("").astype(str) if "bad_bin_reason" in g else ""
        rows.append(out)
    t = pd.concat(rows, ignore_index=True)
    t["PRES_QC"] = np.where(np.isfinite(t["PRES"]), FLAG_GOOD, FLAG_MISSING).astype("i1")
    if absent:
        notes.append(f"no source column for {sorted(absent)}: all missing (flag 9)")
    pos = positions if positions is not None else pd.DataFrame(columns=["lat", "lon", "start_utc"])
    t["station"] = t["cast_id"].map(stations or {}).fillna("")
    t["time_utc"] = t["cast_id"].map(pos["start_utc"] if "start_utc" in pos else {})
    t["latitude"] = pd.to_numeric(t["cast_id"].map(pos["lat"] if "lat" in pos else {}), errors="coerce")
    t["longitude"] = pd.to_numeric(t["cast_id"].map(pos["lon"] if "lon" in pos else {}), errors="coerce")
    nopos = sorted(t.loc[t["latitude"].isna() | t["longitude"].isna(), "cast_id"].unique())
    if nopos:
        notes.append(f"{len(nopos)} casts without a position: {', '.join(nopos)}")
    lead = ["cruise_id", "cast_id", "station", "time_utc", "latitude", "longitude", "PRES", "PRES_QC"]
    rest = []
    for v in VARIABLES:
        rest += [v.name, f"{v.name}_QC"]
    rest += [v.name for v in EXTRAS] + ["BAD_BIN_REASON"]
    return CruiseExport(cruise_id, t[lead + rest], notes)


def flag_summary(t: pd.DataFrame) -> pd.DataFrame:
    """Counts of each flag per variable."""
    qc = [c for c in t.columns if c.endswith("_QC")]
    s = pd.DataFrame({c[:-3]: t[c].value_counts().reindex([1, 2, 3, 4, 9], fill_value=0) for c in qc}).T
    s.columns = [f"flag {c}" for c in s.columns]
    return s


def variables_table() -> pd.DataFrame:
    rows = [dict(name="PRES", long_name="sea water pressure at the bin centre", standard_name="sea_water_pressure",
                 units="dbar", comment="1 dbar Sea-Bird Bin Average bins, down-cast only")]
    for v in VARIABLES + EXTRAS:
        rows.append(dict(name=v.name, long_name=v.long_name, standard_name=v.standard_name, units=v.units,
                         comment=v.comment))
        if v.flagged:
            rows.append(dict(name=f"{v.name}_QC", long_name=f"quality flag for {v.name}",
                             standard_name=f"{v.standard_name} status_flag", units="",
                             comment=f"{FLAG_CONVENTION}: 1 good, 2 not evaluated, 3 questionable, 4 bad, 9 missing"))
    rows.append(dict(name="BAD_BIN_REASON", long_name="why the bin was blanked", standard_name="", units="",
                     comment="metadata/ctd_bad_bins.csv; empty where nothing was blanked"))
    return pd.DataFrame(rows)


def write_csv(exp: CruiseExport, out_dir: Path) -> tuple[Path, Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t = exp.table.copy()
    t["time_utc"] = pd.to_datetime(t["time_utc"], utc=True, errors="coerce").dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    p1 = out_dir / f"{exp.cruise_id}_profiles.csv"
    t.to_csv(p1, index=False, encoding="utf-8", float_format="%.6g")
    p2 = out_dir / f"{exp.cruise_id}_variables.csv"
    variables_table().to_csv(p2, index=False, encoding="utf-8")
    return p1, p2


def _chars(strings, width: int) -> np.ndarray:
    return np.array([list(s.encode("ascii", "replace").decode("ascii").ljust(width)[:width]) for s in strings],
                    dtype="S1")


def write_netcdf(exp: CruiseExport, path: Path, attrs: dict | None = None, history: str = "") -> Path:
    """CF-1.8 profiles, orthogonal multidimensional array (profile x PRES), netCDF-3 64-bit offset."""
    from scipy.io import netcdf_file

    t = exp.table
    casts = list(dict.fromkeys(t["cast_id"]))
    pmin, pmax = np.nanmin(t["PRES"]), np.nanmax(t["PRES"])
    grid = np.arange(np.floor(pmin), np.ceil(pmax) + 0.5, 1.0)
    pi = {c: i for i, c in enumerate(casts)}
    zi = np.searchsorted(grid, t["PRES"].to_numpy(float))
    ci = t["cast_id"].map(pi).to_numpy()
    first = t.drop_duplicates("cast_id").set_index("cast_id").loc[casts]
    time = pd.to_datetime(first["time_utc"], utc=True, errors="coerce")
    tdays = ((time - pd.Timestamp("1970-01-01", tz="UTC")) / pd.Timedelta(days=1)).to_numpy(float)

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    f = netcdf_file(str(path), "w", version=2)
    try:
        f.createDimension("profile", len(casts))
        f.createDimension("PRES", len(grid))
        w = max(8, max(len(c) for c in casts))
        f.createDimension("string_id", w)
        ws = max(4, max((len(s) for s in first["station"].astype(str)), default=4))
        f.createDimension("string_station", ws)

        def put(name, dtype, dims, data, **a):
            v = f.createVariable(name, dtype, dims)
            for k, val in a.items():
                setattr(v, k, val)
            v[:] = data
            return v

        def filled(x):
            x = np.asarray(x, float)
            return np.where(np.isfinite(x), x, FILL)

        put("PRES", "d", ("PRES",), grid, standard_name="sea_water_pressure", long_name="sea water pressure",
            units="dbar", axis="Z", positive="down", comment="centre of the 1 dbar Sea-Bird Bin Average bin")
        put("profile_id", "c", ("profile", "string_id"), _chars(casts, w), cf_role="profile_id",
            long_name="cast identifier")
        put("station", "c", ("profile", "string_station"), _chars(first["station"].astype(str), ws),
            long_name="station name")
        put("TIME", "d", ("profile",), filled(tdays), standard_name="time", long_name="start of the cast",
            units="days since 1970-01-01 00:00:00", calendar="standard", axis="T", _FillValue=np.float64(FILL))
        put("LATITUDE", "d", ("profile",), filled(first["latitude"]), standard_name="latitude",
            long_name="latitude at the start of the cast", units="degrees_north", axis="Y",
            _FillValue=np.float64(FILL))
        put("LONGITUDE", "d", ("profile",), filled(first["longitude"]), standard_name="longitude",
            long_name="longitude at the start of the cast", units="degrees_east", axis="X",
            _FillValue=np.float64(FILL))
        coords = "TIME LATITUDE LONGITUDE PRES"
        for v in VARIABLES + EXTRAS:
            arr = np.full((len(casts), len(grid)), np.nan)
            arr[ci, zi] = t[v.name].to_numpy(float)
            a = dict(long_name=v.long_name, units=v.units, coordinates=coords, _FillValue=np.float64(FILL))
            if v.standard_name:
                a["standard_name"] = v.standard_name
            if v.comment:
                a["comment"] = v.comment
            if v.flagged:
                a["ancillary_variables"] = f"{v.name}_QC"
            put(v.name, "d", ("profile", "PRES"), filled(arr), **a)
            if v.flagged:
                q = np.full((len(casts), len(grid)), FLAG_MISSING, dtype="i1")
                q[ci, zi] = t[f"{v.name}_QC"].to_numpy("i1")
                put(f"{v.name}_QC", "b", ("profile", "PRES"), q, long_name=f"quality flag for {v.name}",
                    standard_name=f"{v.standard_name} status_flag", flag_values=FLAG_VALUES,
                    flag_meanings=FLAG_MEANINGS, conventions=FLAG_CONVENTION, coordinates=coords)

        now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        g = {
            "Conventions": "CF-1.8, ACDD-1.3",
            "featureType": "profile",
            "cdm_data_type": "Profile",
            "cruise_id": exp.cruise_id,
            "processing_level": "L3: calibrated, flagged, 1 dbar down-cast bins",
            "quality_control": FLAG_CONVENTION + "; rules in docs/DATA_EXPORT.md of the processing code",
            "geospatial_lat_min": float(np.nanmin(first["latitude"])) if first["latitude"].notna().any() else FILL,
            "geospatial_lat_max": float(np.nanmax(first["latitude"])) if first["latitude"].notna().any() else FILL,
            "geospatial_lon_min": float(np.nanmin(first["longitude"])) if first["longitude"].notna().any() else FILL,
            "geospatial_lon_max": float(np.nanmax(first["longitude"])) if first["longitude"].notna().any() else FILL,
            "geospatial_vertical_min": float(grid[0]), "geospatial_vertical_max": float(grid[-1]),
            "geospatial_vertical_units": "dbar", "geospatial_vertical_positive": "down",
            "time_coverage_start": time.min().strftime("%Y-%m-%dT%H:%M:%SZ") if time.notna().any() else "",
            "time_coverage_end": time.max().strftime("%Y-%m-%dT%H:%M:%SZ") if time.notna().any() else "",
            "date_created": now,
            "history": f"{now} {history}".strip(),
        }
        g.update({k: v for k, v in (attrs or {}).items() if v not in (None, "")})
        for k, v in g.items():
            setattr(f, k, v if not isinstance(v, (list, tuple)) else ", ".join(map(str, v)))
    finally:
        f.close()
    return path


RECOMMENDED_ATTRS = ("title", "summary", "institution", "project", "platform", "creator_name", "creator_email",
                     "license", "source", "references", "acknowledgement", "keywords")


def missing_attrs(attrs: dict) -> list:
    return [k for k in RECOMMENDED_ATTRS if not str(attrs.get(k, "")).strip()]


def stations_from(meta_dir: Path) -> dict:
    """{cast_id: station} from metadata/stations.csv, when it has both columns."""
    p = Path(meta_dir) / "stations.csv"
    if not p.exists():
        return {}
    s = pd.read_csv(p)
    s.columns = [c.strip().lower() for c in s.columns]
    if not {"cast_id", "station"} <= set(s.columns):
        return {}
    return dict(zip(s["cast_id"].astype(str), s["station"].fillna("").astype(str)))


def safe_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", s)
