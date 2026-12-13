"""Bottle Summary (.btl) files to Pierre's 26-column bottle template, with the full statistics beside it.

    python tools/export_btl_pierre.py P45_08                  # the cruise's L2/CTD/Bottle -> L2/CTD/Bottle/Pierre_CSV
    python tools/export_btl_pierre.py --input <folder or .btl> [--output <folder>]

Writes:
  <cast>.csv                     Pierre's template exactly (26 columns, his header spelling), one file per cast
  <CRUISE>_bottles_pierre.csv    every cast in the template, plus cast_id, source files and one *_source column per
                                 derived quantity saying where each value came from
  <CRUISE>_bottles_native.csv    every bottle with every Sea-Bird variable and statistic exactly as printed
  export_notes.txt               which columns are blank and why, units, caveats; send it with the CSVs

Rules (the reasons are in export_notes.txt):
  - A value Bottle Summary computed is used as printed. A value derived here uses Sea-Bird's own formula and says so in
    its *_source column. A value that cannot be stated honestly stays blank.
  - Secondary-sensor columns (T2, C2, S2, DO 2) stay blank: the SBE 19plus V2 package has one of each sensor.
  - PAR stays blank unless --par-umol-per-joule is given: the logger records umol photons m-2 s-1, the template asks
    for W m-2, and the conversion factor depends on the underwater light spectrum.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional

REPO = Path(__file__).resolve().parents[1]
for _p in (REPO, REPO / "src"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from suncat.btl import (OXYGEN_UMOL_PER_ML, BtlFile, cstar_path_length, depth_salt_water,  # noqa: E402
                        nmea_position, parse_btl)

# Pierre's template, spelled exactly as he sent it (including "[%}" and the leading space before PAR).
TEMPLATE = ["Bottle Position", "Date", "Time", "Longitude", "Latitude", "Depth [m]", "Pressure [dBar]",
            "Temperature [C] 1", "Temperature [C] 2", "Potential Temperature [C] 1", "Potential Temperature [C] 2",
            "Conductivity [S/m] 1", "Conductivity [S/m]2", "Salinity 1", "Salinity 2", "DO [ml/l] 1", "DO [ml/l] 2",
            "DO [umol/kg] 1", "DO [umol/kg] 2", "DO saturation [%] 1", "DO saturation [%}2",
            "Beam Attenuation [1/m]", "Beam Transmission [%}", "Fluorescence [mg/m3]", "Turbidity [NTU]",
            " PAR/Irradiance [W/m2]"]

# Template column -> Sea-Bird short names (as Bottle Summary capitalises them), first found wins.
DIRECT = {
    "Depth [m]": ["DepSM"],
    "Pressure [dBar]": ["PrdM", "PrDM", "PrSM"],
    "Temperature [C] 1": ["Tv290C", "T090C"],
    "Temperature [C] 2": ["T190C", "Tv290C2"],
    "Potential Temperature [C] 1": ["Potemp090C"],
    "Potential Temperature [C] 2": ["Potemp190C"],
    "Conductivity [S/m] 1": ["C0S/m"],
    "Conductivity [S/m]2": ["C1S/m"],
    "Salinity 1": ["Sal00"],
    "Salinity 2": ["Sal11"],
    "DO [ml/l] 1": ["Sbeox0ML/L"],
    "DO [ml/l] 2": ["Sbeox1ML/L"],
    "DO [umol/kg] 1": ["Sbox0Mm/Kg"],
    "DO [umol/kg] 2": ["Sbox1Mm/Kg"],
    "DO saturation [%] 1": ["Sbeox0PS"],
    "DO saturation [%}2": ["Sbeox1PS"],
    "Beam Attenuation [1/m]": ["CStarAt0"],
    "Beam Transmission [%}": ["CStarTr0"],
    "Turbidity [NTU]": ["TurbWETntu0"],
}
O2_UMOL_L = ["Sbeox0Mm/L"]
SIGMA_THETA = ["Sigma-é00", "Sigma-é11"]
PAR = ["Par/sat/log", "Par"]
MONTH_ABBR = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
PROVENANCE = ["cast_id", "source_file", "source_hex_file", "position_source", "depth_source", "do_mll_source",
              "do_umolkg_source", "transmission_source", "fluorescence_column", "par_source"]


def _avg(row: Dict[str, str], names: List[str]) -> tuple:
    """(value, name) of the first variable present with a value in this row, by case-insensitive name."""
    lower = {k.lower(): k for k in row}
    for n in names:
        k = lower.get(f"{n}_avg".lower())
        if k and row[k] != "":
            return row[k], k[: -len("_avg")]
    return "", ""


def pd_notna(v) -> bool:
    """True for a finite number (read_cast_positions gives NaN for a missing or dropped fix)."""
    try:
        return math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


def read_stations(path: Optional[Path]) -> Dict[str, tuple]:
    """cast_id -> (lat, lon) from metadata/stations.csv (columns cast_id, lat_deg, lon_deg)."""
    if path is None or not path.exists():
        return {}
    out = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            try:
                out[r["cast_id"].strip()] = (float(r["lat_deg"]), float(r["lon_deg"]))
            except (KeyError, ValueError, TypeError):
                continue
    return out


def template_row(row: Dict[str, str], btl: BtlFile, ctx: dict) -> tuple:
    out = dict.fromkeys(TEMPLATE, "")
    prov = dict.fromkeys(PROVENANCE, "")
    prov.update(cast_id=row["cast_id"], source_file=row["source_file"], source_hex_file=row["source_hex_file"])
    y, m, d = (int(v) for v in row["date"].split("-"))
    out.update({"Bottle Position": row["bottle_position"], "Date": f"{MONTH_ABBR[m - 1]} {d:02d} {y}",
                "Time": row["time"]})

    for col, names in DIRECT.items():
        out[col], _ = _avg(row, names)

    # Position: the .btl's own NMEA fix, else the cruise's position table (the cast summary or stations.csv)
    pos, src = ctx["nmea"], "btl NMEA header"
    if pos is None and row["cast_id"] in ctx["stations"]:
        pos, src = ctx["stations"][row["cast_id"]], ctx.get("stations_source", "stations.csv")
    if pos is not None:
        out["Latitude"], out["Longitude"] = f"{pos[0]:.5f}", f"{pos[1]:.5f}"
        prov["position_source"] = src

    # Depth: Bottle Summary's depSM, else Sea-Bird's formula from pressure at the cast latitude
    if out["Depth [m]"]:
        prov["depth_source"] = "btl DepSM"
    elif out["Pressure [dBar]"]:
        lat = pos[0] if pos is not None else ctx["latitude"]
        if lat is not None:
            out["Depth [m]"] = f"{depth_salt_water(float(out['Pressure [dBar]']), lat):.3f}"
            where = "cast position" if pos is not None else ctx.get("lat_label", "")
            prov["depth_source"] = f"UNESCO 1983 from pressure, lat {lat:.3f} ({where})"

    # Oxygen: Bottle Summary's values, else from umol/L with Sea-Bird's 44.660 umol per ml
    o2_umol_l, _ = _avg(row, O2_UMOL_L)
    if out["DO [ml/l] 1"]:
        prov["do_mll_source"] = "btl Sbeox0ML/L"
    elif o2_umol_l:
        out["DO [ml/l] 1"] = f"{float(o2_umol_l) / OXYGEN_UMOL_PER_ML:.4f}"
        prov["do_mll_source"] = "Sbeox0Mm/L / 44.660"
    sig, sig_name = _avg(row, SIGMA_THETA)
    if out["DO [umol/kg] 1"]:
        prov["do_umolkg_source"] = "btl Sbox0Mm/Kg"
    elif o2_umol_l and sig:
        out["DO [umol/kg] 1"] = f"{float(o2_umol_l) * 1000.0 / (1000.0 + float(sig)):.3f}"
        prov["do_umolkg_source"] = f"Sbeox0Mm/L x 1000 / (1000 + {sig_name})"

    # Transmission: Sea-Bird's CStarTr0, else from the bottle-mean attenuation and the configured path length
    if out["Beam Transmission [%}"]:
        prov["transmission_source"] = "btl CStarTr0"
    elif out["Beam Attenuation [1/m]"] and ctx["path_length"]:
        c = float(out["Beam Attenuation [1/m]"])
        out["Beam Transmission [%}"] = f"{100.0 * math.exp(-c * ctx['path_length']):.4f}"
        prov["transmission_source"] = f"100 exp(-c x), x = {ctx['path_length']} m, from mean c"

    # Fluorescence: the channel chosen on the command line (which ECO channel is chlorophyll is not settled)
    fl, fl_name = _avg(row, [ctx["fluor_column"]])
    out["Fluorescence [mg/m3]"] = fl
    prov["fluorescence_column"] = fl_name

    # PAR: only converted when a factor is given
    par, par_name = _avg(row, PAR)
    if par and ctx["par_factor"]:
        out[" PAR/Irradiance [W/m2]"] = f"{float(par) / ctx['par_factor']:.4f}"
        prov["par_source"] = f"{par_name} (umol photons m-2 s-1) / {ctx['par_factor']}"
    elif par:
        prov["par_source"] = f"left blank: {par_name} is umol photons m-2 s-1"
    return out, prov


def write_csv(path: Path, fields: List[str], rows: List[dict], encoding: str) -> None:
    with path.open("w", encoding=encoding, newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def notes_text(cruise: str, files: List[BtlFile], mapped: List[tuple], ctx: dict) -> str:
    blank = [c for c in TEMPLATE if all(not m[c] for m, _ in mapped)]
    present = sorted({v for b in files for v in b.variables})
    sources = {}
    for _, p in mapped:
        for k in ("position_source", "depth_source", "do_mll_source", "do_umolkg_source", "transmission_source",
                  "fluorescence_column", "par_source"):
            if p[k]:
                sources.setdefault(k, set()).add(re.sub(r", lat [-0-9.]+", "", p[k]) if k == "depth_source" else p[k])
    lines = [
        f"Bottle export for {cruise}: {len(mapped)} bottles from {len(files)} casts.",
        "",
        "Variables in the .btl files: " + ", ".join(present),
        "Statistics per bottle: " + ", ".join(sorted({'/'.join(b.stats) for b in files})),
        "",
        "Where derived values came from (the per-bottle detail is in the *_source columns of the combined file):",
    ]
    lines += [f"  {k}: {'; '.join(sorted(v))}" for k, v in sorted(sources.items())]
    lines += ["", "Columns blank for every bottle, and why:"]
    why = {
        "Temperature [C] 2": "single temperature sensor (SBE 19plus V2)",
        "Potential Temperature [C] 2": "single temperature sensor",
        "Conductivity [S/m]2": "single conductivity sensor",
        "Salinity 2": "single conductivity sensor",
        "DO [ml/l] 2": "single SBE 43",
        "DO [umol/kg] 2": "single SBE 43",
        "DO saturation [%}2": "single SBE 43",
        "Turbidity [NTU]": "the ECO's backscatter channel is not converted by DatCnv",
        " PAR/Irradiance [W/m2]": "PAR is logged in umol photons m-2 s-1; give --par-umol-per-joule to convert",
        "Potential Temperature [C] 1": "Potemp090C not in the .btl; add it to Bottle Summary's derived variables",
        "DO [umol/kg] 1": "Sbox0Mm/Kg (or sigma-theta) not in the .btl; add it to Bottle Summary's derived variables",
        "DO saturation [%] 1": "Sbeox0PS not in the .btl; add it to Bottle Summary's derived variables",
        "Latitude": "no NMEA fix in the .btl and no position for the cast in the cruise's cast summary or stations.csv "
                    "(tools/make_stations_table.py <CRUISE> --write, then fill lat_deg and lon_deg)",
        "Longitude": "no NMEA fix in the .btl and no position for the cast in the cruise's cast summary or stations.csv "
                     "(tools/make_stations_table.py <CRUISE> --write, then fill lat_deg and lon_deg)",
        "Depth [m]": "no DepSM in the .btl and no latitude to compute it",
        "Beam Transmission [%}": "no CStarTr0 and no C-Star path length found",
    }
    lines += [f"  {c.strip()}: {why.get(c, 'no source variable in the .btl')}" for c in blank] or ["  none"]
    lines += [
        "",
        "Caveats:",
        f"  Fluorescence [mg/m3] is {ctx['fluor_column']} with the .xmlcon's scale factor and dark counts. Which ECO",
        "  channel is chlorophyll, and whether its scale factor is the factory value, is not settled; treat it as",
        "  relative fluorescence until checked against extracted chlorophyll.",
        "  DO from the SBE 43 is uncorrected by Winkler titrations.",
        "  Depth computed at a nominal latitude (07_derive.psa, the one the profiles use) differs from depth at the",
        "  true latitude by under 1 mm at 100 m on this shelf (gravity changes by 8e-6 of itself between 5.0 and",
        "  5.5 degrees N).",
        "  Transmission derived from the mean attenuation differs from the mean of the scan transmissions only at",
        "  second order in the attenuation's spread within the bottle window.",
        "  Template headers are spelled as received ('[%}', 'Conductivity [S/m]2', leading space before PAR).",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cruise", nargs="?", help="cruise id, e.g. P45_08 (reads its L2/CTD/Bottle)")
    ap.add_argument("--input", type=Path, help="a .btl file or a folder of them (instead of the cruise folder)")
    ap.add_argument("-o", "--output", type=Path, help="output folder (default: <input folder>/Pierre_CSV)")
    ap.add_argument("--stations", type=Path, help="a stations.csv to use (default in cruise mode: the positions every "
                    "other step uses, suncat.casts.read_cast_positions: the cruise's <CRUISE>_CTD_cast_summary.csv, "
                    "else metadata/stations.csv)")
    ap.add_argument("--xmlcon", type=Path, help="instrument .xmlcon, for the C-Star path length if the .btl lacks it")
    ap.add_argument("--latitude", type=float, help="latitude for depth when a cast has no position (cruise mode "
                    "defaults to the one in psa/07_derive.psa, which the profiles' depth uses)")
    ap.add_argument("--fluor-column", default="FlECO-AFL", help="which .btl fluorescence variable goes in the "
                    "template (default FlECO-AFL; the second ECO channel is FlECO-AFL1)")
    ap.add_argument("--par-umol-per-joule", type=float, default=None,
                    help="convert PAR to W m-2 by dividing by this (4.57 is McCree's value for daylight in air)")
    a = ap.parse_args(argv)

    if a.input is None and a.cruise is None:
        ap.error("give a cruise id or --input")
    cruise = a.cruise or ""
    stations = a.stations
    xmlcon = a.xmlcon
    latitude, lat_label = a.latitude, "--latitude"
    if a.input is not None:
        src = a.input
    else:
        import project_paths as pp
        src = pp.product_dir(a.cruise, "ctd_bottle")
        if xmlcon is None:
            try:
                xmlcon = pp.find_xmlcon(a.cruise)
            except Exception:
                xmlcon = None
        if latitude is None:
            derive = pp.project_root() / "psa" / "07_derive.psa"
            if derive.exists():
                m = re.search(r'<Latitude\s+value="([-0-9.]+)"', derive.read_text(encoding="utf-8", errors="replace"))
                if m:
                    latitude, lat_label = float(m.group(1)), "07_derive.psa"
    files = sorted(p for p in src.iterdir() if p.is_file() and p.suffix.lower() == ".btl") if src.is_dir() \
        else ([src] if src.is_file() and src.suffix.lower() == ".btl" else [])
    if not files:
        ap.error(f"no .btl files in {src}")
    out = a.output or (src if src.is_dir() else src.parent) / "Pierre_CSV"

    # Cast ids: <CRUISE>_CTD_<n> in the pipeline's spelling, whatever case Bottle Summary wrote the file name in
    # (it wrote p45_08_ctd_03.btl on P45_08). In cruise mode anything else (a GUI test run's _test.btl) is skipped.
    cast_ids, skipped = {}, []
    for p in files:
        m = re.fullmatch(r"(.+)_CTD_(\d+)", p.stem, re.I)
        if m is None or (a.cruise and m.group(1).upper() != a.cruise.upper()):
            skipped.append(p.name)
            continue
        cid = f"{(a.cruise or m.group(1)).upper()}_CTD_{m.group(2)}"
        if cid in cast_ids.values():
            ap.error(f"two .btl files for {cid}: {p.name} and "
                     f"{next(k.name for k, v in cast_ids.items() if v == cid)}")
        cast_ids[p] = cid
    if skipped:
        print(f"Skipped (not <CRUISE>_CTD_<n>.btl): {', '.join(skipped)}")
    if not cast_ids:
        ap.error(f"no <CRUISE>_CTD_<n>.btl files in {src}")
    cruise = cruise or next(iter(cast_ids.values())).rsplit("_CTD_", 1)[0]

    # Parse everything before writing anything: one malformed file stops the export instead of thinning it.
    parsed = []
    for p, cid in cast_ids.items():
        b = parse_btl(p)
        b.cast_id = cid
        for r in b.rows:
            r["cast_id"] = cid
        parsed.append(b)
    station_src = "stations.csv"
    if stations is not None or not a.cruise:
        station_pos = read_stations(stations)
    else:
        # The same positions step06 and step08 use: the cast summary first, then stations.csv (P45_07 has only the
        # cast summary, so reading stations.csv alone left its export without positions).
        import project_paths as pp
        from suncat.casts import read_cast_positions
        pos = read_cast_positions(pp.cruise_metadata_dir(a.cruise), a.cruise, list(cast_ids.values()))
        station_pos = {c: (float(r["lat"]), float(r["lon"])) for c, r in pos.iterrows()
                       if pd_notna(r["lat"]) and pd_notna(r["lon"])}
        if len(pos):
            station_src = f"cast start position ({pos['source'].iloc[0]})"
    xml_len = cstar_path_length(xmlcon.read_text(encoding="utf-8", errors="replace")) \
        if xmlcon is not None and Path(xmlcon).exists() else None

    out.mkdir(parents=True, exist_ok=True)
    mapped_all, native_all, native_fields = [], [], ["cast_id", "source_file", "source_hex_file",
                                                     "bottle_position", "date", "time"]
    for b in parsed:
        ctx = {"nmea": nmea_position(b.header), "stations": station_pos, "stations_source": station_src,
               "latitude": latitude,
               "lat_label": lat_label,
               "path_length": cstar_path_length("\n".join(b.header)) or xml_len,
               "fluor_column": a.fluor_column, "par_factor": a.par_umol_per_joule}
        mapped = [template_row(r, b, ctx) for r in b.rows]
        # Every template header is ASCII, so the per-cast files carry no byte-order mark.
        write_csv(out / f"{b.cast_id}.csv", TEMPLATE, [m for m, _ in mapped], "utf-8")
        mapped_all += mapped
        native_all += b.rows
        native_fields += [f for f in b.fields if f not in native_fields]
        missing_fl = sum(1 for _, p in mapped if not p["fluorescence_column"])
        print(f"{b.path.name}: {len(b.rows)} bottles ({'/'.join(b.stats)})"
              + (f"; {a.fluor_column} absent" if missing_fl else ""))

    write_csv(out / f"{cruise}_bottles_pierre.csv", TEMPLATE + PROVENANCE, [{**m, **p} for m, p in mapped_all],
              "utf-8")
    # Sea-Bird names can hold non-ASCII (sigma-theta), so the native file carries a BOM for Excel.
    write_csv(out / f"{cruise}_bottles_native.csv", native_fields, native_all, "utf-8-sig")
    notes = notes_text(cruise, parsed, mapped_all, {"fluor_column": a.fluor_column})
    (out / "export_notes.txt").write_text(notes, encoding="utf-8")
    print(f"\n{len(native_all)} bottles from {len(parsed)} casts -> {out}\n")
    print(notes)
    return 0


if __name__ == "__main__":
    sys.exit(main())
