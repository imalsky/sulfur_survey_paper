"""Fetch MAST product lists (metadata only) for the chosen program/observation pairs.
Writes products_all.csv: one row per unique science file (uncal, rateints, calints).
"""

import csv, re
from astroquery.mast import Observations

Observations.TIMEOUT = 60
OBS = list(csv.DictReader(open("obs_all.csv")))
TARGETS = [  # (target, mode, program, obs number)
    ("WASP-39b", "NIRSpec G395H", 1366, 3),
    ("WASP-39b", "NIRSpec G395H", 5634, 1),
    ("HAT-P-26b", "NIRSpec G395H", 1312, 3),
    ("HAT-P-26b", "NIRSpec G395H", 1312, 104),
    ("WASP-127b", "NIRSpec G395H", 2437, 1),
    ("WASP-96b", "NIRSpec G395H", 4082, 1),
    ("TOI-1130b", "NIRSpec G395H", 3385, 1),
    ("TOI-1130b", "NIRSpec G395H", 3385, 2),
    ("HAT-P-1b", "NIRSpec G395H", 5924, 8),
    ("WASP-166b", "NIRSpec G395M", 2062, 3),
    ("HAT-P-12b", "NIRSpec G395M", 1281, 2),
    ("Kepler-12b", "NIRSpec PRISM", 3969, 1),
    ("Kepler-12b", "NIRSpec PRISM", 3969, 5),
    ("WASP-107b", "NIRCam F322W2", 1185, 8),
    ("WASP-107b", "NIRCam F444W", 1185, 9),
    ("HD 189733b", "NIRCam F444W", 1185, 1),
    ("HD 189733b", "NIRCam F322W2", 1633, 4),
    ("HD 189733b", "NIRCam F444W", 1633, 5),
    ("HD 189733b", "NIRCam F322W2", 1274, 1),
    ("HD 209458b", "NIRCam F322W2", 1274, 2),
    ("HD 209458b", "NIRCam F444W", 1274, 3),
]
EXTRA = [  # known-answer test candidates (BOWIE-ALIGN is program 3838 in MAST)
    ("TrES-4b", "BOWIE-ALIGN G395H", 3838, 1),
    ("KELT-7b", "BOWIE-ALIGN G395H", 3838, 2),
    ("NGTS-2b", "BOWIE-ALIGN G395H", 3838, 3),
    ("WASP-15b", "BOWIE-ALIGN G395H", 3838, 4),
    ("HAT-P-30b", "BOWIE-ALIGN G395H", 3838, 5),
    ("WASP-17b", "G395H (not 3838)", 1353, 3),
    ("WASP-17b", "G395H (not 3838)", 1353, 4),
    ("WASP-94Ab", "G395H (not 3838)", 3154, 1),
]
import sys

OUTFILE = "products_all.csv"
if len(sys.argv) > 1 and sys.argv[1] == "extra":
    TARGETS, OUTFILE = EXTRA, "products_extra.csv"
rows_by_key = {}
for r in OBS:
    m = re.match(r"jw(\d{5})-?o?(\d{3})", r["obs_id"])
    if m:
        rows_by_key.setdefault((int(m.group(1)), int(m.group(2))), []).append(r)
out = []
cache = {}


def products_for(obsids):
    """Return the MAST product-list rows of the given observation ids, queried 20 at a time."""
    res = []
    ids = [str(i) for i in obsids]
    for i in range(0, len(ids), 20):
        res.extend(list(Observations.get_product_list(ids[i : i + 20])))
    return res


def want(name):
    """Return True if the file name is an uncal, rateints or calints product."""
    return name.endswith(("_uncal.fits", "_rateints.fits", "_calints.fits"))


for tgt, mode, prog, obsn in TARGETS:
    if obsn is None:
        continue
    key = (prog, obsn)
    rows = rows_by_key.get(key, [])
    prods = products_for(sorted({r["obsid"] for r in rows}))
    seen = set()
    for p in prods:
        n = p["productFilename"]
        if not want(n) or n in seen:
            continue
        if not n.startswith("jw%05d%03d" % key):
            continue
        seen.add(n)
        out.append(
            dict(
                target=tgt,
                mode=mode,
                program=prog,
                obs=obsn,
                file=n,
                size=int(p["size"]),
                rights=p["dataRights"],
                obsID=p["obsID"],
            )
        )
    print(tgt, mode, key, len(rows), "obs rows;", len(seen), "files", flush=True)
with open(OUTFILE, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
