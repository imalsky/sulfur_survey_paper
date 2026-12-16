"""Rebuild the survey spectra with the survey builder and compare them with the files in data/survey.

Applies the wavelength cuts and the overlap rule to each product of the six survey cases, and prints whether bin
count, wavelength, depth and error match the saved csv file. Uses the survey builder of vulcan-retrieval.
"""

import sys, numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_build")
import build_survey as B
from planets import PLANETS

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/"
for p in PLANETS:
    if p["case"] not in ("w17b", "wasp94ab", "ngts2b", "hatp30b", "wasp15b", "tres4b"):
        continue
    data = []
    for group, visit, name, src in p["products"]:
        d = B.load(src)
        hi_cut = B.WL_HI_MIRI if any(g == "MIRI" for g, *_ in p["products"]) else B.WL_HI
        sel = (d[0] >= B.WL_LO) & (d[0] <= hi_cut)
        data.append([group, visit, tuple(x[sel] for x in d), name, src[0]])
    cuts = B.overlap_rule(data)
    print(p["case"], cuts)
    for group, visit, (wl, lo, hi, dep, err), name, _ in data:
        f = np.loadtxt(R + f"data/survey/{p['case']}/{name}", delimiter=",", skiprows=1)
        ok = (
            len(f) == len(wl)
            and np.allclose(f[:, 1], wl, rtol=1e-8)
            and np.allclose(f[:, 4] ** 2, dep, rtol=1e-6)
            and np.allclose(2 * f[:, 4] * f[:, 5], err, rtol=1e-4)
        )
        print("  ", name, len(wl), "matches file:", ok, "raw n(before overlap) n/a")
