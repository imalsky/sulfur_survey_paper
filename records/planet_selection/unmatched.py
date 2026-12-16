"""List MAST timeseries targets (relevant modes) not matched by position, to check for name/position misses."""

import csv, glob, collections

matched = {r["obsid"] for r in csv.DictReader(open("mast_matches.csv"))}
rows = []
for fn in glob.glob("mast_NIRSPEC_*.csv") + glob.glob("mast_NIRCAM_*.csv"):
    rows += list(csv.DictReader(open(fn)))
nan = [r for r in rows if r["s_ra"] in ("", "nan") or r["s_dec"] in ("", "nan")]
print("rows with NaN coords:", len(nan), collections.Counter(r["dataproduct_type"] for r in nan))
seen = set()
c = collections.defaultdict(set)
for r in rows:
    if r["obsid"] in seen:
        continue
    seen.add(r["obsid"])
    if r["dataproduct_type"] != "timeseries" or r["obsid"] in matched:
        continue
    c[
        (
            r["target_name"],
            r["proposal_id"],
            r["instrument_name"],
            r["filters"],
            r["s_ra"][:7],
            r["s_dec"][:7],
            r["obs_title"][:45],
        )
    ].add(r["obsid"])
for k in sorted(c):
    print(k, len(c[k]))
