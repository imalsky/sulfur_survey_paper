"""Stars, visits and spectral bins of the limb-darkening grid check (imported by coverage.py, coeffs.py, bias.py).

usage: imported only; run the three scripts with the Eureka! interpreter, `-E -s`, from this folder.

Stars and orbits come from records/planet_parameters/reduction_params.csv. Visit windows: NIRSpec G395H/G395M from
data/inhouse_reductions/manifest.csv, every other mode from records/planet_selection/new_mode_visits/visits.csv,
HAT-P-1b G395H 5924/8 from all_jwst_visits.csv (hours only, transit centred: an assumption). G395 bins are the
in-house R = 100 edges; every other mode uses geometric R = 100 edges, MIRI LRS 0.25 um bins.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
OUT = PAPER / "scratch/ld_grids"
LD_DATA = OUT / "exotic_ld_data_extra"
PARAMS_CSV = PAPER / "records/planet_parameters/reduction_params.csv"
MANIFEST_CSV = PAPER / "data/inhouse_reductions/manifest.csv"
VISITS_CSV = PAPER / "records/planet_selection/new_mode_visits/visits.csv"
ALL_VISITS_CSV = PAPER / "records/planet_selection/all_jwst_visits.csv"
INHOUSE = PAPER / "data/inhouse_reductions"

R_BIN = 100.0  # resolving power of the bins, lambda / delta lambda
MIRI_BIN_UM = 0.25  # MIRI LRS bin width, um
HOURS_PER_DAY = 24.0

# The 15 planets of methods.md "The 15 planets" (first table), as named in reduction_params.csv.
PLANETS = {
    "WASP-39b": "WASP-39 b",
    "WASP-94Ab": "WASP-94 A b",
    "HD 209458b": "HD 209458 b",
    "HAT-P-26b": "HAT-P-26 b",
    "HD 189733b": "HD 189733 b",
    "HAT-P-12b": "HAT-P-12 b",
    "WASP-15b": "WASP-15 b",
    "HAT-P-30b": "HAT-P-30 b",
    "WASP-166b": "WASP-166 b",
    "WASP-96b": "WASP-96 b",
    "Kepler-12b": "Kepler-12 b",
    "TOI-1130b": "TOI-1130 b",
    "NGTS-2b": "NGTS-2 b",
    "HAT-P-1b": "HAT-P-1 b",
    "WASP-80b": "WASP-80 b",
}

# Visits of the methods.md table, (mode, program, observation). SOSS orders 1 and 2 are one visit, two modes.
VISITS = {
    "WASP-39b": [
        ("F322W2", 1366, 2),
        ("G395H", 1366, 3),
        ("PRISM", 1366, 4),
        ("SOSS1", 1366, 1),
        ("SOSS2", 1366, 1),
        ("MIRI", 2783, 1),
    ],
    "WASP-94Ab": [("G395H", 3154, 1), ("SOSS1", 5924, 4), ("SOSS2", 5924, 4)],
    "HD 209458b": [("F322W2", 1274, 2), ("F444W", 1274, 3), ("MIRI", 2667, 51)],
    "HAT-P-26b": [("G395H", 1312, 3)],
    "HD 189733b": [("F322W2", 1633, 4), ("F444W", 1633, 5)],
    "HAT-P-12b": [("G395M", 1281, 2), ("SOSS1", 1281, 3), ("SOSS2", 1281, 3), ("MIRI", 1281, 1)],
    "WASP-15b": [("G395H", 3838, 4)],
    "HAT-P-30b": [("G395H", 3838, 5)],
    "WASP-166b": [("G395M", 2062, 3), ("SOSS1", 2062, 4), ("SOSS2", 2062, 4)],
    "WASP-96b": [("G395H", 4082, 1), ("SOSS1", 2734, 2), ("SOSS2", 2734, 2)],
    "Kepler-12b": [("PRISM", 3969, 1)],
    "TOI-1130b": [("G395H", 3385, 2), ("SOSS1", 3385, 4), ("SOSS2", 3385, 4)],
    "NGTS-2b": [("G395H", 3838, 3)],
    "HAT-P-1b": [("G395H", 5924, 8)],
    "WASP-80b": [("F322W2", 1185, 2), ("F444W", 1185, 103), ("MIRI", 1177, 1)],
}

# Mode -> (Eureka! meta.inst, meta.filter, SOSS order, list of contiguous segments (lo, hi) in um).
# A segment is one Eureka! Stage 4 call: a NIRSpec G395H detector, or the whole band of any other mode.
MODES = {
    "F322W2": ("nircam", "F322W2", None, [(2.45, 3.95)]),
    "F444W": ("nircam", "F444W", None, [(3.89, 5.045)]),
    "MIRI": ("miri", "LRS", None, [(5.0, 10.0)]),
    "G395H": ("nirspec", "G395H", None, "inhouse"),
    "G395M": ("nirspec", "G395M", None, "inhouse"),
    "PRISM": ("nirspec", "PRISM", None, [(0.6, 5.3)]),
    "SOSS1": ("niriss", "CLEAR", 1, [(0.85, 2.81)]),
    "SOSS2": ("niriss", "CLEAR", 2, [(0.63, 0.85)]),
}
INHOUSE_EDGES = {
    "G395H": ["WASP-39b/spectrum/G395H_NRS1_R100.csv", "WASP-39b/spectrum/G395H_NRS2_R100.csv"],
    "G395M": ["HAT-P-12b/spectrum/G395M_NRS1_R100.csv"],
}


@dataclass(frozen=True)
class Star:
    """Host star and orbit of one planet (reduction_params.csv)."""

    teff: float  # K
    logg: float  # cgs dex
    mh: float  # dex
    period: float  # d
    a_rs: float
    inc: float  # deg
    rp: float  # Rp/R*


@dataclass(frozen=True)
class Window:
    """Time window of one visit, hours relative to mid-transit."""

    start_h: float
    end_h: float
    note: str


def stars() -> dict[str, Star]:
    """Return the 15 host stars and orbits, keyed by the survey's planet name."""
    p = pd.read_csv(PARAMS_CSV).set_index("pl_name")
    missing = [n for n in PLANETS.values() if n not in p.index]
    if missing:
        raise KeyError(f"{missing} not in {PARAMS_CSV}")
    return {
        k: Star(
            float(p.at[n, "st_teff"]),
            float(p.at[n, "st_logg"]),
            float(p.at[n, "st_met"]),
            float(p.at[n, "pl_orbper"]),
            float(p.at[n, "pl_ratdor"]),
            float(p.at[n, "pl_orbincl"]),
            float(p.at[n, "pl_ratror"]),
        )
        for k, n in PLANETS.items()
    }


def segments(mode: str) -> list[np.ndarray]:
    """Return the bin edges (um) of each contiguous segment of a mode."""
    seg = MODES[mode][3]
    if seg == "inhouse":
        out = []
        for f in INHOUSE_EDGES[mode]:
            d = pd.read_csv(INHOUSE / f)
            out.append(np.append(d["wave_low"].to_numpy(), d["wave_hig"].to_numpy()[-1]))
        return out
    lo, hi = seg[0]
    if mode == "MIRI":
        return [np.arange(lo, hi + 1e-9, MIRI_BIN_UM)]
    n = round(np.log(hi / lo) * R_BIN)
    return [np.geomspace(lo, hi, n + 1)]


def window(planet: str, mode: str, program: int, obs: int) -> Window:
    """Return the visit's time window relative to the catalogue mid-transit."""
    if mode in ("G395H", "G395M") and planet != "HAT-P-1b":
        m = pd.read_csv(MANIFEST_CSV)
        r = m[(m.planet == planet) & (m.program == program) & (m.obs == obs)]
        if len(r) != 1:
            raise KeyError(f"{planet} {program}/{obs}: {len(r)} rows in {MANIFEST_CSV}")
        r = r.iloc[0]
        dur = (r.visit_end_mjd_utc - r.visit_start_mjd_utc) * HOURS_PER_DAY
        off = float(r.transit_centre_minus_visit_mid_h)
        return Window(-off - dur / 2, -off + dur / 2, "manifest.csv visit window")
    if planet == "HAT-P-1b":
        a = pd.read_csv(ALL_VISITS_CSV)
        r = a[(a.planet == "HAT-P-1 b") & (a.program == program) & (a.obs == obs)].iloc[0]
        return Window(-r.hours / 2, r.hours / 2, "all_jwst_visits.csv hours; transit centred (assumed)")
    v = pd.read_csv(VISITS_CSV)
    r = v[(v.planet == PLANETS[planet]) & (v.program == program) & (v.observation == obs)]
    if len(r) != 1:
        raise KeyError(f"{planet} {program}/{obs}: {len(r)} rows in {VISITS_CSV}")
    r = r.iloc[0]
    dur, off = float(r.duration_h), float(r.tc_minus_exp_mid_h)
    if r.baseline_after_T4_h < 0 or r.baseline_before_T1_h < 0:
        # HD 209458b 2667/51: the catalogue ephemeris puts T4 after the end of the exposure. The bias test needs a
        # full transit, so the window is centred with the visit's length; the row is flagged in the logs.
        return Window(
            -dur / 2, dur / 2, f"visits.csv puts the transit outside the exposure (tc-mid {off:+.2f} h); window centred"
        )
    return Window(-off - dur / 2, -off + dur / 2, "visits.csv window")
