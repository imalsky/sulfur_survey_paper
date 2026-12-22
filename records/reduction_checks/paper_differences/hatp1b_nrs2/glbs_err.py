"""HAT-P-1b NRS2: depth errors and bar slope against the published Eureka! column for one Stage 4 light-curve set
(fixed LD, our orbit, least squares with chi2/dof scaled to 1), next to production.
usage: glbs_err.py LABEL LCDATA"""
import os
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

LABEL, LCF = sys.argv[1:3]
base = fl.load("nrs2")
d = xr.open_dataset(LCF)
f, e = d.data.values.copy(), d.err.values.copy()
f[d.mask.values] = np.nan
e[d.mask.values] = np.nan
d.close()
W = 0.5 * (base["wave_low"] + base["wave_hi"])
_, dE, eE = fl.reference("NRS2", "EurTD")
_, dT, eT = fl.reference("NRS2", "TswTD")
lines = []
for name, lc in (("production", base), (LABEL, dict(base, flux=f, err=e))):
    v = [fl.Fitter(lc, ch, base["ld_quad"][ch]).fit() for ch in range(len(W))]
    dd = np.array([x["rp"] ** 2 * 1e6 for x in v])
    ee = np.array([2 * x["rp"] * x["rp_err"] * 1e6 for x in v])
    bE, bT = fl.bar_slope(W, dE, eE, dd, ee), fl.bar_slope(W, dT, eT, dd, ee)
    up = W > 4.65
    yE = dE - dd
    lines.append(f"{name}: median depth error {np.median(ee):.1f} ppm (Eureka! {np.median(eE):.1f}, ratio "
                 f"{np.median(ee / eE):.3f}); Eureka! minus this slope {bE['slope']:+.1f} +- {bE['slope_err_scaled']:.1f}, "
                 f"step {yE[up].mean() - yE[np.logical_not(up)].mean():+.1f}; Tswift minus this {bT['slope']:+.1f}")
out = f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/logs/err_{LABEL}.log"
with open(out + ".tmp", "w") as fh:
    fh.write("\n".join(lines) + "\n")
os.replace(out + ".tmp", out)
print("\n".join(lines))
