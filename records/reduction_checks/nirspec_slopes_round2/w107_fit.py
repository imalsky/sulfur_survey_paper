"""WASP-107b NRS2: least-squares refit of a pub-grid Stage 4 light-curve file (our orbit, the file's Stage 4 LD fixed,
c0 + c1, production spot window clipped), slope against Sing et al. 2024 with the production bar errors held, and
the paired difference from the production least-squares base (records/.../g395h_slope/logs/case_base_nrs2.csv).

usage: w107_fit.py LABEL LCFILE   (writes logs/w107_depths_<LABEL>.csv)
"""

import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs"
label, path = sys.argv[1], sys.argv[2]
fl.lcfile = lambda det: path
lc = fl.load("nrs2")
prod = fl.production("nrs2")
dp, ep = fl.reference("nrs2", prod)
assert np.allclose(0.5 * (lc["wave_low"] + lc["wave_hi"]), prod.wave, atol=1e-5), "bins differ"
keep = fl.keep_mask(len(lc["t"]))
d = np.array([fl.Fitter(lc, ch, lc["ld_quad"][ch], fl.OURS["nrs2"], keep).fit()["rp"] ** 2 * 1e6 for ch in range(len(prod))])
w = prod.wave.to_numpy()
pd.DataFrame({"wave": w, "depth": d}).to_csv(f"{OUT}/w107_depths_{label}.csv", index=False)
s = fl.bar(w, d, prod.e.to_numpy(), dp, ep)
base = pd.read_csv(f"{fl.LOGS}/case_base_nrs2.csv").sort_values("ch").d.to_numpy()
y = d - base
coef = np.polyfit(w - w.mean(), y, 1)
r = y - np.polyval(coef, w - w.mean())
se = np.std(r, ddof=2) / np.sqrt(np.sum((w - w.mean()) ** 2))
print(f"{label}: vs Sing {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}), med {s['med_abs']:.3f}; "
      f"minus production lsq base: slope {coef[0]:+.1f} +- {se:.1f} ppm/um, mean {y.mean():+.1f}, rms {np.std(y):.1f}")
