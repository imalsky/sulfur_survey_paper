"""Write data/inhouse_reductions/manifest.csv: every visit in targets.toml with the phase that shows it is a transit.

usage: manifest.py MAST_TIMESERIES_CSV

Visit start and end come from the MAST level-3 rows (t_min, t_max, MJD) of the given metadata table. A
target row is accepted only if the planet's transit centre falls inside the visit: the catalogue ephemeris
prediction, or, where targets.toml gives t0_start_bjd (a measured mid-time), that time. A target that fails
makes the script exit non-zero. Excluded visits are listed with their reason and never reduced.
"""
import csv
import sys

from reduce import PRODUCTS, load_targets

BJD_MINUS_MJD = 2400000.5
HOURS_PER_DAY = 24.0
MODES = {"G395H": "NIRSpec G395H", "G395M": "NIRSpec G395M"}


def visit_window(rows: list[dict], program: str, obs: int) -> tuple[float, float, str]:
    tag = f"jw0{program}-o{obs:03d}"
    hit = [r for r in rows if r["obs_id"].startswith(tag)]
    if not hit:
        raise KeyError(f"no MAST level-3 row starts with {tag}")
    return min(float(r["t_min"]) for r in hit), max(float(r["t_max"]) for r in hit), hit[0]["filters"]


def main() -> None:
    rows = list(csv.DictReader(open(sys.argv[1])))
    table = load_targets()
    out, bad = [], []
    for name, t in table.items():
        if name in ("defaults", "excluded"):
            continue
        start, end, filters = visit_window(rows, t["program"], t["obs"])
        mid_bjd = 0.5 * (start + end) + BJD_MINUS_MJD
        epoch = round((mid_bjd - t["t0_bjd"]) / t["period"])
        tc_cat = t["t0_bjd"] + epoch * t["period"]
        tc = t.get("t0_start_bjd") or tc_cat
        inside = start + BJD_MINUS_MJD < tc < end + BJD_MINUS_MJD
        dets = sorted(k for k, v in t.items() if isinstance(v, dict))
        out.append({"planet": name, "program": t["program"], "obs": t["obs"], "mode": MODES[t["grating"]],
                     "mast_filters": filters, "detectors": "+".join(dets),
                     "visit_start_mjd_utc": f"{start:.5f}", "visit_end_mjd_utc": f"{end:.5f}",
                     "catalogue_t0_bjd": t["t0_bjd"], "period_d": t["period"], "epoch": epoch,
                     "catalogue_phase_at_visit_mid": f"{(mid_bjd - tc_cat) / t['period']:+.3f}",
                     "transit_centre_used_bjd": f"{tc:.5f}",
                     "transit_centre_minus_visit_mid_h": f"{(tc - mid_bjd) * HOURS_PER_DAY:+.2f}",
                     "event": "transit" if inside else "not a transit of this planet",
                     "evidence": t.get("transit_evidence", "catalogue ephemeris (pscomppars) puts the transit inside the visit"),
                     "reduce": "yes" if inside else "no", "reason": "" if inside else "transit centre outside the visit"})
        if not inside:
            bad.append(name)
    for x in table.get("excluded", []):
        start, end, filters = visit_window(rows, x["program"], x["obs"])
        t = table[x["planet"]]
        mid_bjd = 0.5 * (start + end) + BJD_MINUS_MJD
        epoch = round((mid_bjd - t["t0_bjd"]) / t["period"])
        out.append({"planet": x["planet"], "program": x["program"], "obs": x["obs"], "mast_filters": filters,
                    "visit_start_mjd_utc": f"{start:.5f}", "visit_end_mjd_utc": f"{end:.5f}",
                    "catalogue_t0_bjd": t["t0_bjd"], "period_d": t["period"], "epoch": epoch,
                    "catalogue_phase_at_visit_mid": f"{(mid_bjd - t['t0_bjd'] - epoch * t['period']) / t['period']:+.3f}",
                    "event": x["reason"], "reduce": "no", "reason": x["reason"]})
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
