"""Fetch the start values the light-curve fits need for the survey planets.

Source: NASA Exoplanet Archive composite table (pscomppars). These are start values and prior
centres only: every fitted orbit comes from the data. Writes reduction_params.csv beside this file.
"""

import csv
import io
import pathlib
import urllib.parse
import urllib.request

TIMEOUT_S = 120
PLANETS = [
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
    "WASP-107 b",
    "GJ 3470 b",
    "TrES-4 b",
    "HAT-P-11 b",
    "LTT 9779 b",
]
COLUMNS = [
    "pl_name",
    "pl_orbper",
    "pl_tranmid",
    "pl_trandur",
    "pl_ratdor",
    "pl_orbincl",
    "pl_ratror",
    "st_teff",
    "st_logg",
    "st_met",
]

names = ",".join(f"'{p}'" for p in PLANETS)
query = f"select {','.join(COLUMNS)} from pscomppars where pl_name in ({names})"
url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": query, "format": "csv"})
rows = list(csv.DictReader(io.StringIO(urllib.request.urlopen(url, timeout=TIMEOUT_S).read().decode())))
found = {r["pl_name"] for r in rows}
if found != set(PLANETS):
    raise SystemExit(f"the Archive returned no row for {sorted(set(PLANETS) - found)}")
empty = [(r["pl_name"], c) for r in rows for c in COLUMNS if r[c] == ""]
if empty:
    raise SystemExit(f"empty Archive values, fill them from the discovery paper: {empty}")
out = pathlib.Path(__file__).with_name("reduction_params.csv")
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, COLUMNS)
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: PLANETS.index(r["pl_name"])))
print(f"wrote {out} with {len(rows)} planets")
