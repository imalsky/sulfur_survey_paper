"""Injection test: multiply every channel by an extra transit of depth k (lambda - 7.5 um) and refit with the
control (production ramp replica, optspec, cut 6) and the CASCADe CPM (stdspec, cut 10). The recovered slope change
over the 25 compared bins is the response of each method to a real chromatic depth change.

usage: python inject.py SLOPE_PPM_PER_UM
"""
import sys

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work")
import numpy as np

import run_tests as R

k = float(sys.argv[1]) * 1e-6
for store in (R.LC, R.LCC):
    for ext, L in store.items():
        for i, w in enumerate(L["wave"]):
            dd = k * (w - 7.5)
            p, m = R.E.transit(L["t"], np.sqrt(0.0185), R.U[i], R.ORB)
            base = m.light_curve(p)
            p.rp = np.sqrt(0.0185 + dd)
            L["flux"][i] = L["flux"][i] * m.light_curve(p) / base
V = R.variants()
x = R.lcs.pinned_bins().mean(axis=1)[:25]
dprod, eprod = R.E.production_pub()
dcas, ecas = R.E.cascade_pub()
w = 1 / np.hypot(eprod, ecas[:25])
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/hatp12b_cascade/work"
NAMES = {"R_opt_c6": "out_v2", "C_std_c75": "out_v2c", "C_std_c195": "out_v2c"}
base = {n: np.load(f"{OUT}/{d}/depths_{n}.npy")[0] for n, d in NAMES.items()}
for n in NAMES:
    d, _ = R.fit_variant(n, V[n], np.arange(R.NT))
    s = np.polyfit(x - x.mean(), d - base[n], 1, w=w)[0] * 1e6
    print(f"{n}: injected {sys.argv[1]} ppm/um, recovered {s:.1f} ppm/um, mean change {np.mean(d - base[n]) * 1e6:.1f} ppm",
          flush=True)
