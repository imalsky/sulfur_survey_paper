"""Print the most precise archive values for the host and planet parameters of the six survey planets.

For each planet, lists the four most precise a/Rs rows and mass rows of the saved NASA Exoplanet Archive tables, with
their references, and the composite row.
"""

import csv, html, re, numpy as np

H = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/hosts_params/"
names = ["WASP-17 b", "WASP-94 A b", "NGTS-2 b", "HAT-P-30 b", "WASP-15 b", "TrES-4 b"]


def ref(s):
    """Return a reference string with HTML tags removed."""
    return html.unescape(re.sub(r"<[^>]+>", "", s)).strip()


ars = list(csv.DictReader(open(H + "ars/ars_ps_rows.csv")))
mass = list(csv.DictReader(open(H + "mass_ps_rows.csv")))
comp = {r["pl_name"]: r for r in csv.DictReader(open(H + "pscomppars.csv"))}
RSUN, MJUP, AU = 6.957e10, 1.89813e30, 1.495978707e13
G = 6.6743e-8
for n in names:
    print("=====", n)
    rs = [r for r in ars if r["pl_name"] == n and r["pl_ratdor"]]
    for r in sorted(
        rs, key=lambda r: (float(r["pl_ratdorerr1"] or 9) - float(r["pl_ratdorerr2"] or 0)) / 2 / float(r["pl_ratdor"])
    )[:4]:
        print(
            " ars",
            ref(r["pl_refname"]),
            r["pl_pubdate"],
            r["pl_ratdor"],
            r["pl_ratdorerr1"],
            r["pl_ratdorerr2"],
            r["default_flag"],
            "st_rad",
            r["st_rad"],
            r["st_teff"],
        )
    ms = [r for r in mass if r["pl_name"] == n and r["pl_bmassj"]]
    for r in sorted(
        ms, key=lambda r: (float(r["pl_bmassjerr1"] or 9) - float(r["pl_bmassjerr2"] or 0)) / 2 / float(r["pl_bmassj"])
    )[:4]:
        print(
            " mass",
            ref(r["pl_refname"]),
            r["pl_pubdate"],
            r["pl_bmassj"],
            r["pl_bmassjerr1"],
            r["pl_bmassjerr2"],
            r["pl_bmassprov"],
            r["pl_bmassjlim"],
        )
    c = comp[n]
    print(" comp:", c["st_teff"], c["st_rad"], c["st_logg"], c["pl_bmassj"], c["pl_ratdor"], c["pl_eqt"])
