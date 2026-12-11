"""Dry run of step01's Section start: where the old rule and the new one start each cast. Reads only.

    python tools/section_onset_dryrun.py P45_06 P45_07 P45_08
    python tools/section_onset_dryrun.py P45_08 --plot          one figure per cast, for review

For every cast it reads the file Section reads (the Cell TM output, else the stage before it) and prints:
    p_max        the cast's deepest pressure (dbar, smoothed over 1 s)
    now          where the current Section file starts (L1/CTD/Section), as processed
    made_by      which rule that start matches: "old rule", "new rule" or "neither"
    old          the old rule recomputed (suncat.section.legacy_descent_onset); it should equal `now`
    new          the new rule (suncat.section.final_descent_start)
    regained     old minus new (dbar of down-cast the new rule keeps that the old one cut)
    stop         why the new rule's walk-back stopped: 'soak or dip' (the package came back near the surface after
                 a soak), 'soak, no return' (a still period, no return), 'start of record' (no soak found)
    soak         the deepest point before the near-surface turn, or the still period's depth (dbar)
    rise         the largest upward excursion kept inside the descent (dbar): heave and loops, for Loop Edit
`old` includes step01's shallow-cast floor as it was until Dec 2026 (on a cast shallower than SHALLOW_CAST_MAX_DB, the
first crossing of SECTION_SHALLOW_FLOOR_DB if earlier, which on a cast with a soak lies before the soak); `new` is
step01 now, where the floor only reports a shallow cast that starts deeper than it (`floor` column). Both settings
are read from step01. Writes <cruise>/_audit/section_onset_dryrun.csv, and with --plot
<cruise>/_audit/section_onset/<cast>.png. Changes no product: rerun step01 to apply the new rule.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "src"))
import project_paths as pp  # noqa: E402
from suncat.section import final_descent_start, legacy_descent_onset  # noqa: E402

STEP01 = REPO / "processing_scripts" / "notebook" / "step01_run_sbe_processing_v2.py"
NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")     # fixed-width fields can touch: split on numbers
INPUT_STAGES = ("ctd_celltm", "ctd_align", "ctd_filter", "ctd_datcnv")


def step01_setting(name: str) -> float:
    m = re.search(rf"^{name}\s*=\s*([0-9.]+)", STEP01.read_text(encoding="utf-8"), re.M)
    if not m:
        raise SystemExit(f"{name} not found in {STEP01.name}")
    return float(m.group(1))


def read_pressure(path: Path) -> tuple[np.ndarray, float]:
    head, body = path.read_text(encoding="latin-1", errors="replace").split("*END*", 1)
    names = [ln.split("=", 1)[1].split(":")[0].strip() for ln in head.splitlines() if ln.startswith("# name ")]
    low = [n.lower() for n in names]
    j = next((i for i, n in enumerate(low) if n in ("prdm", "prm", "prsm") or n.startswith("prdm")), None)
    if j is None:
        j = next(i for i, n in enumerate(low) if "pr" in n and "spar" not in n)
    m = re.search(r"#\s*interval\s*=\s*seconds\s*:\s*([0-9.eE+-]+)", head)
    fs = 1.0 / float(m.group(1)) if m else 24.0
    p = [float(v[j]) if len(v) == len(names) else np.nan
         for v in (NUM.findall(ln) for ln in body.splitlines() if ln.strip())]
    return np.array(p, float), fs


def find(folder: Path, cast: str, suffix: str = "") -> Path | None:
    """The .cnv in `folder` for `cast`, case-insensitively (step01 writes p45_08_ctd_01_sec.cnv)."""
    if not folder.exists():
        return None
    want = cast.lower()
    hits = sorted(f for f in folder.glob("*.cnv") if f.stem.lower() == want + suffix
                  or (not suffix and re.sub(r"_[a-z]+$", "", f.stem.lower()) == want))
    return hits[0] if hits else None


def section_input(cruise: str, cast: str) -> Path | None:
    for key in INPUT_STAGES:
        hit = find(pp.product_dir(cruise, key), cast)
        if hit is not None:
            return hit
    return None


def with_floor(start: int, p: np.ndarray, shallow_max: float, floor: float) -> int:
    """step01's shallow-cast floor: on a cast shallower than shallow_max, never start below `floor` dbar."""
    if np.nanmax(p) < shallow_max:
        imax = int(np.nanargmax(p))
        at = np.where(p[:imax + 1] >= floor)[0]
        return min(start, int(at[0]) if at.size else 0)
    return start


def plot(cast, p, fs, old, new, info, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = np.arange(p.size) / fs / 60
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(t, p, color="0.35", lw=0.8)
    ax.axvline(t[old], color="#d62728", lw=1.2, ls="--", label=f"old start {p[old]:.1f} dbar")
    ax.axvline(t[new], color="#1f77b4", lw=1.4, label=f"new start {p[new]:.1f} dbar ({info['stop']})")
    ax.invert_yaxis(); ax.set_xlabel("time from the start of the record (min)"); ax.set_ylabel("pressure (dbar)")
    ax.set_title(cast, fontsize=10); ax.legend(fontsize=8, frameon=False, loc="lower right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(out, dpi=130); plt.close(fig)


def dryrun(cruise: str, make_plots: bool = False) -> pd.DataFrame:
    shallow_max, floor = step01_setting("SHALLOW_CAST_MAX_DB"), step01_setting("SECTION_SHALLOW_FLOOR_DB")
    sec_dir = pp.product_dir(cruise, "ctd_section")
    casts = []
    for key in INPUT_STAGES:                              # cast names as the input stage writes them
        d = pp.product_dir(cruise, key)
        casts = sorted({re.sub(r"_[a-z]+$", "", f.stem) for f in d.glob("*.cnv")}) if d.exists() else []
        if casts:
            break
    out_dir = pp.cruise_dir(cruise) / "_audit"
    rows = []
    for cast in casts:
        src = section_input(cruise, cast)
        if src is None:
            rows.append(dict(cast=cast, note="no Section input file")); continue
        p, fs = read_pressure(src)
        old = with_floor(legacy_descent_onset(p, fs), p, shallow_max, floor)
        new, info = final_descent_start(p, fs)
        floor_note = ("shallow cast starts deeper than the floor" if np.nanmax(p) < shallow_max and p[new] > floor else "")
        cur = find(sec_dir, cast, "_sec")
        now = float(read_pressure(cur)[0][0]) if cur is not None else np.nan
        rows.append(dict(cast=cast, p_max=round(info["p_max"], 1), now=round(now, 1), old=round(float(p[old]), 1),
                         new=round(float(p[new]), 1), regained=round(float(p[old] - p[new]), 1), stop=info["stop"],
                         soak=round(info["soak_db"], 1) if np.isfinite(info["soak_db"]) else np.nan,
                         rise=round(info["largest_rise_db"], 1), floor=floor_note, old_scan=old, new_scan=new, input=src.name,
                         made_by="" if not np.isfinite(now) else "new rule" if abs(now - p[new]) < 0.05 else
                                 "old rule" if abs(now - p[old]) < 0.05 else "neither",
                         note="" if not np.isfinite(now) or min(abs(now - p[old]), abs(now - p[new])) < 0.05 else
                              "the Section file matches neither rule: was step01 run with other settings?"))
        if make_plots:
            (out_dir / "section_onset").mkdir(parents=True, exist_ok=True)
            plot(cast, p, fs, old, new, info, out_dir / "section_onset" / f"{cast}.png")
    T = pd.DataFrame(rows)
    out_dir.mkdir(parents=True, exist_ok=True)
    T.to_csv(out_dir / "section_onset_dryrun.csv", index=False, encoding="utf-8-sig")
    return T


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cruises", nargs="+")
    ap.add_argument("--plot", action="store_true", help="one figure per cast in <cruise>/_audit/section_onset/")
    a = ap.parse_args()
    for cruise in a.cruises:
        T = dryrun(cruise, a.plot)
        print(f"\n{cruise}: Section start, old rule against new (dbar; reads only)")
        if T.empty:
            print("  no casts found"); continue
        cols = ["cast", "p_max", "now", "made_by", "old", "new", "regained", "stop", "soak", "rise", "floor"]
        with pd.option_context("display.width", 160, "display.max_columns", 20):
            print(T[[c for c in cols if c in T]].to_string(index=False))
        if "regained" not in T:
            print("  no cast had a Section input file"); continue
        ok = T.dropna(subset=["regained"])
        moved = ok[ok["regained"].abs() >= 0.5]
        print(f"  {len(moved)} of {len(ok)} casts start at least 0.5 dbar shallower with the new rule; "
              f"median gain on those {moved['regained'].median():.1f} dbar" if len(moved) else
              f"  no cast moves by 0.5 dbar or more")
        notes = T[T.get("note", pd.Series("", index=T.index)).astype(str).str.len() > 0] if "note" in T else T.iloc[0:0]
        for _, r in notes.iterrows():
            print(f"  NOTE {r['cast']}: {r['note']}")
        print(f"  -> {pp.cruise_dir(cruise) / '_audit' / 'section_onset_dryrun.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
