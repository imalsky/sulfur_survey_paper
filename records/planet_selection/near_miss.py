"""For MAST timeseries rows not matched to a cuts-1-4 planet, list archive planets within 0.01 deg and why they fail."""

import csv, glob, math


def f(x):
    """Return x as a float, or None if it is empty or not a number."""
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


arch = list(csv.DictReader(open("pscomppars_transiting.csv")))
cand_names = {r["pl_name"] for r in csv.DictReader(open("cuts_1to4.csv"))}
matched = {r["obsid"] for r in csv.DictReader(open("mast_matches.csv"))}
rows = []
seen = set()
for fn in glob.glob("mast_NIRSPEC_*.csv") + glob.glob("mast_NIRCAM_*.csv"):
    for r in csv.DictReader(open(fn)):
        if r["obsid"] in seen:
            continue
        seen.add(r["obsid"])
        rows.append(r)
R = 0.01
out = {}
for r in rows:
    if r["dataproduct_type"] != "timeseries" or r["obsid"] in matched:
        continue
    ra = float(r["s_ra"])
    dec = float(r["s_dec"])
    for p in arch:
        if abs(float(p["dec"]) - dec) > R:
            continue
        if math.hypot((float(p["ra"]) - ra) * math.cos(math.radians(dec)), float(p["dec"]) - dec) > R:
            continue
        teff = f(p["st_teff"])
        rd = f(p["pl_ratdor"])
        if rd is None and f(p["pl_orbsmax"]) and f(p["st_rad"]):
            rd = f(p["pl_orbsmax"]) * 215.032 / f(p["st_rad"])
        teq = teff / math.sqrt(2 * rd) if teff and rd else None
        out[(p["pl_name"], r["target_name"], r["proposal_id"], r["filters"])] = (
            p["pl_bmassj"],
            None if teq is None else round(teq),
            teff,
        )
for k, v in sorted(out.items()):
    print(k, "mass", v[0], "Teq", v[1], "Teff", v[2])
