"""Print the NIRISS and NRS1 bins of WASP-17b and WASP-94Ab that lie in their shared wavelength range.

Also prints the last NIRISS and first NRS1 wavelengths, to see the bins near the overlap edge.
Uses the survey builder of vulcan-retrieval.
"""

import sys, numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_build")
import build_survey as B
from planets import PLANETS

for p in PLANETS:
    if p["case"] not in ("w17b", "wasp94ab"):
        continue
    data = {}
    for group, visit, name, src in p["products"]:
        d = B.load(src)
        hi_cut = B.WL_HI_MIRI if any(g == "MIRI" for g, *_ in p["products"]) else B.WL_HI
        sel = (d[0] >= B.WL_LO) & (d[0] <= hi_cut)
        data[group] = tuple(x[sel] for x in d)
    a, b = data["NIRISS"], data["NRS1"]
    lo = max(a[1].min(), b[1].min())
    hi = min(a[2].max(), b[2].max())
    print(p["case"], "shared range %.4f-%.4f" % (lo, hi))
    for nm, d in (("NIRISS", a), ("NRS1", b)):
        w, bl, bh, dep, e = d
        s = (w >= lo) & (w <= hi)
        print(
            "  ",
            nm,
            "bins in range:",
            [
                (round(x, 4), round(y * 1e6), round(z * np.sqrt(h - l) * 1e6))
                for x, y, z, h, l in zip(w[s], e[s], e[s], bh[s], bl[s])
            ],
            "median sigma*sqrt(dw) ppm*sqrt(um): %.1f" % (np.median(e[s] * np.sqrt(bh[s] - bl[s])) * 1e6),
        )
    print(
        "   NIRISS bins before cut near edge:",
        [(round(x, 4)) for x in a[0][-3:]],
        "NRS1 first:",
        [round(x, 4) for x in b[0][:3]],
    )
