"""Write data/inhouse_reductions/manifest.csv: every visit in targets.toml with the phase that shows it is a transit.

usage: manifest.py MAST_TIMESERIES_CSV

Visit start and end come from the MAST level-3 rows (t_min, t_max, MJD) of the given metadata table. A target row is
accepted only if the planet's transit centre falls inside the visit: the prediction of the targets.toml ephemeris
(the catalogue's, or a measured mid-time where its comment says so), or, where targets.toml gives t0_start_bjd (a
measured mid-time), that time. A target with `fixed_orbit` (its white-light fit holds the orbit) is accepted as a
partial transit when a contact (centre plus or minus half of t14_h) falls inside the visit. A target that fails makes
the script exit non-zero. Excluded visits are listed with their reason and never reduced; a target table kept for an
excluded visit (a reserve) gives only its ephemeris to the excluded row.
"""

import csv
import sys

from reduce import PRODUCTS, load_targets

BJD_MINUS_MJD = 2400000.5
HOURS_PER_DAY = 24.0
# Each mode's name in the manifest and the MAST "filters" token that shows the visit is in that mode.
MODES = {
    "G395H": ("NIRSpec G395H", "G395H"),
    "G395M": ("NIRSpec G395M", "G395M"),
    "F322W2": ("NIRCam F322W2", "F322W2"),
    "F444W": ("NIRCam F444W", "F444W"),
    "MIRI_LRS": ("MIRI LRS", "P750L"),
    "SOSS": ("NIRISS SOSS", "GR700XD"),
}


def visit_window(rows: list[dict], program: str, obs: int, token: str | None = None) -> tuple[float, float, str]:
    """Start and end (MJD) and filters of one observation's level-3 rows; with a token, only the rows of that mode."""
    tag = f"jw0{program}-o{obs:03d}"
    hit = [r for r in rows if r["obs_id"].startswith(tag)]
    if not hit:
        raise KeyError(f"no MAST level-3 row starts with {tag}")
    if token is not None:
        hit = [r for r in hit if token in r["filters"].split(";")]
        if not hit:
            raise ValueError(f"no MAST level-3 row of {tag} holds {token}, so the visit is not in that mode")
    return min(float(r["t_min"]) for r in hit), max(float(r["t_max"]) for r in hit), hit[0]["filters"]


def main() -> None:
    """Write manifest.csv from the MAST metadata table given on the command line; exit non-zero on a non-transit."""
    rows = list(csv.DictReader(open(sys.argv[1])))
    table = load_targets()
    out, bad = [], []
    excluded = {(x["program"], x["obs"]) for x in table.get("excluded", [])}
    for name, t in table.items():
        if name in ("defaults", "excluded") or (t["program"], t["obs"]) in excluded:
            continue
        if t["mode"] not in MODES:
            raise KeyError(f"{name}: mode {t['mode']} has no entry in manifest.py MODES {sorted(MODES)}")
        mode, token = MODES[t["mode"]]
        start, end, filters = visit_window(rows, t["program"], t["obs"], token)
        mid_bjd = 0.5 * (start + end) + BJD_MINUS_MJD
        epoch = round((mid_bjd - t["t0_bjd"]) / t["period"])
        tc_cat = t["t0_bjd"] + epoch * t["period"]
        tc = t.get("t0_start_bjd") or tc_cat
        lo, hi = start + BJD_MINUS_MJD, end + BJD_MINUS_MJD
        inside = lo < tc < hi
        half = 0.5 * t["t14_h"] / HOURS_PER_DAY
        partial = (
            not inside
            and t.get("fixed_orbit", table["defaults"]["fixed_orbit"])
            and (lo < tc - half < hi or lo < tc + half < hi)
        )
        dets = sorted(k for k, v in t.items() if isinstance(v, dict))
        out.append(
            {
                "planet": name,
                "program": t["program"],
                "obs": t["obs"],
                "mode": mode,
                "mast_filters": filters,
                "detectors": "+".join(dets),
                "visit_start_mjd_utc": f"{start:.5f}",
                "visit_end_mjd_utc": f"{end:.5f}",
                "t0_bjd": t["t0_bjd"],
                "period_d": t["period"],
                "epoch": epoch,
                "phase_at_visit_mid": f"{(mid_bjd - tc_cat) / t['period']:+.3f}",
                "transit_centre_used_bjd": f"{tc:.5f}",
                "transit_centre_minus_visit_mid_h": f"{(tc - mid_bjd) * HOURS_PER_DAY:+.2f}",
                "event": "transit"
                if inside
                else "partial transit, orbit fixed"
                if partial
                else "not a transit of this planet",
                "evidence": t.get(
                    "transit_evidence", "catalogue ephemeris (pscomppars) puts the transit inside the visit"
                ),
                "reduce": "yes" if inside or partial else "no",
                "reason": "" if inside or partial else "transit centre outside the visit",
            }
        )
        if not (inside or partial):
            bad.append(name)
    for x in table.get("excluded", []):
        start, end, filters = visit_window(rows, x["program"], x["obs"])
        # the ephemeris of the planet's first table (a G395 table is named by the planet, a NIRCam or MIRI one by visit)
        t = next(v for k, v in table.items() if k not in ("defaults", "excluded") and v.get("planet", k) == x["planet"])
        mid_bjd = 0.5 * (start + end) + BJD_MINUS_MJD
        epoch = round((mid_bjd - t["t0_bjd"]) / t["period"])
        out.append(
            {
                "planet": x["planet"],
                "program": x["program"],
                "obs": x["obs"],
                "mast_filters": filters,
                "visit_start_mjd_utc": f"{start:.5f}",
                "visit_end_mjd_utc": f"{end:.5f}",
                "t0_bjd": t["t0_bjd"],
                "period_d": t["period"],
                "epoch": epoch,
                "phase_at_visit_mid": f"{(mid_bjd - t['t0_bjd'] - epoch * t['period']) / t['period']:+.3f}",
                "event": x["reason"],
                "reduce": "no",
                "reason": x["reason"],
            }
        )
    keys = list(out[0].keys())
    with open(PRODUCTS / "manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(out)
    if bad:
        raise SystemExit(f"not a transit of the named planet: {bad}; see manifest.csv")
    print("MANIFEST_OK", len(out), "rows")


if __name__ == "__main__":
    main()
