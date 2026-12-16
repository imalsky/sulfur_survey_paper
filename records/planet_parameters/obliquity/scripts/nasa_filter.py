"""Print the obliquity columns of the Archive PS table for the sample planets. Usage: nasa_filter.py <ps_table.csv>."""

import csv, re, sys

names = [
    "WASP-39",
    "WASP-107",
    "HAT-P-12",
    "WASP-17",
    "HD 209458",
    "WASP-96",
    "WASP-166",
    "WASP-94",
    "TOI-1130",
    "Kepler-12",
    "HD 189733",
    "WASP-80",
    "HAT-P-26",
    "WASP-127",
    "HAT-P-1 ",
    "NGTS-2",
    "HAT-P-30",
    "WASP-15",
    "TrES-4",
    "WASP-52",
]
rows = list(csv.DictReader(open(sys.argv[1])))
for r in rows:
    n = r["pl_name"] + " "
    if any(n.startswith(x if x.endswith(" ") else x + " ") or n.startswith(x) and n[len(x)] in " A" for x in names):
        ref = re.sub(r"<[^>]*>", "", r["pl_refname"]).strip()
        print(
            r["pl_name"],
            r["pl_projobliq"],
            r["pl_projobliqerr1"],
            r["pl_projobliqerr2"],
            "psi",
            r["pl_trueobliq"],
            r["pl_trueobliqerr1"],
            r["pl_trueobliqerr2"],
            "Teff",
            r["st_teff"],
            ref,
            r["default_flag"],
        )
