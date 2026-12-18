"""Profile -2 lnL of an NGTS-2b white-light ramp fit over r1 (other parameters optimised at each r1), with the
batman rebuild of bic_ml.py.

usage: r1_profile.py U1 U2 RUN_DIR (a ramp run folder)
"""

import glob
import sys

import batman
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.optimize import minimize

PER = 4.511164
run = sys.argv[3]
tab = Table.read(glob.glob(run + "S5_*Table_Save_white.txt")[0], format="ascii.ecsv")
lcerr = np.ma.filled(np.ma.asarray(tab["lcerr"], dtype=float), np.nan)
resid0 = np.ma.filled(np.ma.asarray(tab["lcdata"] - tab["model"], dtype=float), np.nan)
keep = np.isfinite(lcerr) & np.isfinite(resid0) & (lcerr > 0)
t_all = np.asarray(tab["time"], float)
t, y = t_all[keep], np.asarray(tab["lcdata"], float)[keep]
med = pd.read_csv(run + "S5_emcee_fitparams_white.csv").set_index("Parameter")["50th"]
keys = list(med.index)
err = lcerr[keep] / med["scatter_mult"]
pm = batman.TransitParams()
pm.per, pm.ecc, pm.w, pm.limb_dark, pm.u, pm.t0, pm.rp, pm.a, pm.inc = (
    PER,
    0.0,
    90.0,
    "quadratic",
    [float(sys.argv[1]), float(sys.argv[2])],
    0.39,
    0.1,
    7.7,
    87.4,
)
bm = batman.TransitModel(pm, t)
tl, tr = t - t_all.mean(), t - t_all[0]
ix = {q: i for i, q in enumerate(keys)}


def m2lnl(p):
    """-2 ln L of the ramp model at parameters p."""
    pm.rp, pm.t0, pm.inc, pm.a = p[ix["rp"]], p[ix["t0"]], p[ix["inc"]], p[ix["a"]]
    m = bm.light_curve(pm) * (p[ix["c0"]] + p[ix["c1"]] * tl) * (1 + p[ix["r0"]] * np.exp(-p[ix["r1"]] * tr))
    s = err * p[ix["scatter_mult"]]
    return float(np.sum(((y - m) / s) ** 2 + np.log(2 * np.pi * s**2)))


base = med.to_numpy(float)
free = [i for q, i in ix.items() if q != "r1"]
n = len(t)
print(run.split("ramp_rule/")[1][:60], "N", n)
for r1 in (1.0, 1.5, 2, 3, 5, 8, 12, 18, 25, 35, 50, 70, 100, 150, 250, 500):
    best = None
    for r0 in (-3e-2, -1e-2, -3e-3, -1e-3, -3e-4, 3e-4, 1e-3):
        p0 = base.copy()
        p0[ix["r1"]] = r1
        p0[ix["r0"]] = r0

        def f(x):
            """-2 ln L with r1 and the r0 start held, the rest x."""
            p = p0.copy()
            p[free] = x
            return m2lnl(p)

        r = minimize(
            f,
            p0[free],
            method="Nelder-Mead",
            options={"maxiter": 40000, "maxfev": 40000, "xatol": 1e-10, "fatol": 1e-7},
        )
        r = minimize(
            f, r.x, method="Nelder-Mead", options={"maxiter": 40000, "maxfev": 40000, "xatol": 1e-10, "fatol": 1e-7}
        )
        if best is None or r.fun < best[0]:
            best = (r.fun, r.x[free.index(ix["r0"])])
    print(f"  r1 {r1:6.1f}  BIC {best[0] + 9 * np.log(n):10.2f}  r0 {best[1] * 1e6:8.0f} ppm", flush=True)
