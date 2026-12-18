"""BIC as white_bic reads it (model at Eureka!'s saved marginal medians) against the BIC at the maximum likelihood,
for NGTS-2b white-light fits (linear and ramp). Model rebuilt with batman, checked against the saved table.

usage: bic_ml.py U1_NRS1 U2_NRS1 U1_NRS2 U2_NRS2 RUN_DIR...
"""

import glob
import os
import sys

import batman
import h5py
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.optimize import minimize

PER = 4.511164
R1MAX = float(os.environ.get("R1MAX", "500"))  # the uniform prior's upper bound
LD = {"nrs1": [float(sys.argv[1]), float(sys.argv[2])], "nrs2": [float(sys.argv[3]), float(sys.argv[4])]}
for run in sys.argv[5:]:
    det = "nrs1" if "/nrs1/" in run else "nrs2"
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
        LD[det],
        0.39,
        0.1,
        7.7,
        87.4,
    )
    bm = batman.TransitModel(pm, t)
    tl, tr = t - t_all.mean(), t - t_all[0]
    ix = {q: i for i, q in enumerate(keys)}

    def model(p):
        """The white-light model at parameters p."""
        pm.rp, pm.t0, pm.inc, pm.a = p[ix["rp"]], p[ix["t0"]], p[ix["inc"]], p[ix["a"]]
        m = bm.light_curve(pm) * (p[ix["c0"]] + p[ix["c1"]] * tl)
        if "r1" in ix:
            m = m * (1 + p[ix["r0"]] * np.exp(-p[ix["r1"]] * tr))
        return m

    def m2lnl(p):
        """-2 ln L at parameters p, infinite outside the r1 prior."""
        if "r1" in ix and not 1.0 <= p[ix["r1"]] <= R1MAX:  # the uniform prior's support
            return 1e30
        s = err * p[ix["scatter_mult"]]
        return float(np.sum(((y - model(p)) / s) ** 2 + np.log(2 * np.pi * s**2)))

    pmed = med.to_numpy(float)
    chk = np.max(np.abs(model(pmed) - np.asarray(tab["model"], float)[keep]))
    with h5py.File(run + "S5_emcee_samples_white.h5") as f:
        X = np.stack([np.asarray(f[q][:], float) for q in keys], 1)
    idx = np.random.default_rng(0).choice(len(X), 3000, replace=False)
    vals = np.array([m2lnl(X[i]) for i in idx])
    starts = [pmed, X[idx[np.argmin(vals)]]]
    if "r1" in ix:  # also start at each r1 edge, the rest from the best sample
        for e in (1.0 + 1e-6, R1MAX - 1e-6):
            s1 = X[idx[np.argmin(vals)]].copy()
            s1[ix["r1"]] = e
            starts.append(s1)
    starts = [s if m2lnl(s) < 1e29 else pmed for s in starts]
    best = None
    for s0 in starts:
        r = minimize(
            m2lnl, s0, method="Nelder-Mead", options={"maxiter": 60000, "maxfev": 60000, "xatol": 1e-10, "fatol": 1e-7}
        )
        if best is None or r.fun < best.fun:
            best = r
    k, n = len(keys), len(t)
    pen = k * np.log(n)
    print(
        f"{run.split('ramp_rule/')[1][:48]:48s} k={k} model check {chk:.1e}; "
        f"BIC at saved medians {m2lnl(pmed) + pen:10.2f}; "
        f"best sample {vals.min() + pen:10.2f}; at ML {best.fun + pen:10.2f}"
        + (f" (r1 {best.x[ix['r1']]:.1f}, r0 {best.x[ix['r0']] * 1e6:.0f} ppm)" if "r1" in ix else "")
    )
