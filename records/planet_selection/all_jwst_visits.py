"""List every JWST spectroscopic time-series visit of the 20 sample planets, with what it observed.

For each visit: instrument and mode, program and observation, date, whether it is public, the program's principal
investigator, and the event it holds (transit, eclipse, phase curve or neither) from the Archive ephemeris in
`records/planet_parameters/reduction_params.csv`. Writes `all_jwst_visits.csv` beside this file. Metadata only.
"""

import csv
import pathlib
import re

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astroquery.mast import Observations

HERE = pathlib.Path(__file__).resolve().parent
PARAMS = HERE.parent / "planet_parameters" / "reduction_params.csv"
CANDIDATES = HERE / "candidates.csv"
SAMPLE = [
    "WASP-39 b",
    "WASP-94 A b",
    "HD 209458 b",
    "HAT-P-26 b",
    "HD 189733 b",
    "HAT-P-12 b",
    "WASP-15 b",
    "HAT-P-30 b",
    "WASP-166 b",
    "WASP-96 b",
    "Kepler-12 b",
    "TOI-1130 b",
    "NGTS-2 b",
    "WASP-69 b",
    "HAT-P-1 b",
    "WASP-80 b",
    "WASP-131 b",
    "WASP-63 b",
    "HATS-72 b",
    "WASP-6 b",
]
CONE_DEG = 0.01  # 36 arcsec: wide enough for proper motion and pointing offsets, narrow enough to hold one host
MIN_EXPOSURE_S = 1800.0  # shorter exposures are acquisition or calibration frames, not a time series
MAST_TIMEOUT_S = 120

# The Archive ephemeris of TOI-1130 b is stale (the system has transit timing variations): it puts the transit
# that visit 3385/2 holds at phase 0.45. This mid-transit time is measured from that visit's light curve
# (code/reduction_pipeline/targets.toml, t0_start_bjd), and Barat et al. 2026 date the same transit to 20 Aug 2024.
MEASURED_T0_BJD = {"TOI-1130 b": 2460543.0656}


def event(t_min: float, t_max: float, period: float, t0: float) -> str:
    """Classify a visit (JD start and end) by the predicted mid-transit and mid-eclipse times it contains."""

    def holds(offset: float) -> bool:
        n = round(((t_min + t_max) / 2 - t0 - offset) / period)
        return t_min < t0 + offset + n * period < t_max

    transit, eclipse = holds(0.0), holds(period / 2)
    if transit and eclipse:
        return "phase curve"
    return "transit" if transit else "eclipse" if eclipse else "neither"


def main() -> None:
    """Query MAST for each sample planet and write all_jwst_visits.csv."""
    Observations.TIMEOUT = MAST_TIMEOUT_S
    params = {r["pl_name"]: r for r in csv.DictReader(open(PARAMS))}
    coords = {r["pl_name"]: (float(r["ra"]), float(r["dec"])) for r in csv.DictReader(open(CANDIDATES))}
    now_mjd = Time.now().mjd
    rows = []
    for planet in SAMPLE:
        ra, dec = coords[planet]
        table = Observations.query_criteria(
            obs_collection="JWST",
            coordinates=SkyCoord(ra * u.deg, dec * u.deg),
            radius=CONE_DEG * u.deg,
            intentType="science",
        )
        period = float(params[planet]["pl_orbper"])
        t0 = MEASURED_T0_BJD.get(planet, float(params[planet]["pl_tranmid"]))
        seen = {}
        for r in table:
            m = re.match(r"jw(\d{5})-?o?(\d{3})", str(r["obs_id"]))
            if m is None or np.ma.is_masked(r["t_exptime"]) or float(r["t_exptime"]) < MIN_EXPOSURE_S:
                continue
            if not np.isfinite(np.ma.filled(np.ma.asarray([r["t_min"], r["t_max"]], dtype=float), np.nan)).all():
                continue  # planned, not yet observed
            key = (int(m.group(1)), int(m.group(2)), str(r["instrument_name"]), str(r["filters"]))
            t_min, t_max = float(r["t_min"]) + 2400000.5, float(r["t_max"]) + 2400000.5
            if key in seen:  # several products of one visit: keep the widest time span
                seen[key][0], seen[key][1] = min(seen[key][0], t_min), max(seen[key][1], t_max)
                continue
            release = float("nan") if np.ma.is_masked(r["t_obs_release"]) else float(r["t_obs_release"])
            seen[key] = [t_min, t_max, release, str(r["proposal_pi"]), str(r["obs_title"])[:70]]
        for (program, obs, instrument, filters), (t_min, t_max, release, pi, title) in sorted(seen.items()):
            rows.append(
                {
                    "planet": planet,
                    "program": program,
                    "obs": obs,
                    "instrument": instrument,
                    "filters": filters,
                    "date": Time(t_min, format="jd").iso[:10],
                    "hours": round(24 * (t_max - t_min), 2),
                    "event": event(t_min, t_max, period, t0),
                    "public": "yes" if release <= now_mjd else "no",
                    "release": Time(release, format="mjd").iso[:10] if release == release else "",
                    "pi": pi,
                    "title": title,
                }
            )
        print(planet, len(seen), flush=True)
    with open(HERE / "all_jwst_visits.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
