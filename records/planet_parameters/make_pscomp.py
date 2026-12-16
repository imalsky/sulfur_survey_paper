"""Select the needed columns, and every `*_reflink` column, of the Archive PS composite table.

Reads `downloads/nasa/all.csv`, writes `pscomppars.csv`, and prints the requested columns that are missing.
"""

import csv

src = "downloads/nasa/all.csv"
rows = list(csv.DictReader(open(src)))
cols = list(rows[0].keys())
base = [
    "pl_name",
    "hostname",
    "pl_orbper",
    "pl_tranmid",
    "pl_ratdor",
    "pl_orbincl",
    "pl_imppar",
    "pl_ratror",
    "pl_radj",
    "pl_bmassj",
    "pl_bmassj" + "err1",
    "pl_bmassjerr2",
    "pl_bmassprov",
    "pl_eqt",
    "st_teff",
    "st_tefferr1",
    "st_tefferr2",
    "st_rad",
    "st_raderr1",
    "st_raderr2",
    "st_mass",
    "st_masserr1",
    "st_logg",
    "st_loggerr1",
    "st_loggerr2",
    "st_met",
    "st_meterr1",
    "st_meterr2",
    "st_spectype",
    "sy_kmag",
]
missing = [c for c in base if c not in cols]
print("missing", missing)
keep = [c for c in base if c in cols] + [c for c in cols if c.endswith("_reflink") and c not in base]
w = csv.writer(open("pscomppars.csv", "w"))
w.writerow(keep)
for r in rows:
    w.writerow([r[c] for c in keep])
print(len(keep))
