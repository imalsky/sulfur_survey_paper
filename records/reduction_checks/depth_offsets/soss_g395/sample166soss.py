"""WASP-166b SOSS: sampled estimator of Mayo et al. 2025 (emcee, posterior median of rp, u1 u2 U(0, 1)) against
least squares, on the record's orbit, no clip, our light curves; errors times our production scatter_mult (held).
Every STRIDE-th compared channel, to fit one CPU. Output: sample166soss.csv and the mean shift with its error.
usage: sample166soss.py STRIDE NSTEPS NBURN
"""
import glob
import sys
import time

import batman
import emcee
import numpy as np
import pandas as pd

import mylib as M

STRIDE, NSTEPS, NBURN = (int(x) for x in sys.argv[1:4])
T = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-166b_SOSS/order1"
v = M.load("WASP-166b_SOSS", "order1")
sm = {}
for f in glob.glob(f"{T}/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
    t = pd.read_csv(f).set_index("Parameter")
    sm[int(f.rsplit("_ch", 1)[1].split(".")[0])] = t.loc["scatter_mult", "50th"]
edges = np.loadtxt(f"{T}/bins_pub.txt")
chans = [int(np.flatnonzero((abs(edges[:, 0] - a) < 1e-6) & (abs(edges[:, 1] - b) < 1e-6))[0]) for a, b in zip(v["lo"], v["hi"])]
ob = dict(t0=60309.39093268732, per=5.44354215, a=11.067521144230552, inc=87.77690843085097)
rng = np.random.default_rng(1)
rows = []
for k in range(0, len(v["flux"]), STRIDE):
    t0 = time.time()
    f, e, msk = v["flux"][k], v["err"][k], v["mask"][k]
    good = np.isfinite(f) & np.logical_not(msk) & np.isfinite(e) & (e > 0)
    tt, ff, ee = v["time"][good], f[good], e[good]
    med = np.median(ff)
    ff, ee = ff / med, ee / med * sm[chans[k]]
    d_lsq, uu = M.fit_channel(v["time"], f, e, msk, ob, ("free", v["ld"][k]), clip=[])
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = ob["t0"], ob["per"], ob["a"], ob["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = np.sqrt(d_lsq), "quadratic", list(uu)
    m = batman.TransitModel(q, tt)
    tm = tt.mean()

    def lnp(p):
        if not (0 <= p[3] <= 1 and 0 <= p[4] <= 1 and 0 < p[0] < 0.2):
            return -np.inf
        q.rp, q.u = p[0], [p[3], p[4]]
        r = (ff - m.light_curve(q) * (p[1] + p[2] * (tt - tm))) / ee
        return -0.5 * np.sum(r * r)

    # c0, c1 start from a quick evaluation: the least-squares fit's baseline is not returned, so start at 1, 0
    p0 = np.array([np.sqrt(d_lsq), 1.0, 0.0, np.clip(uu[0], 0.02, 0.98), np.clip(uu[1], 0.02, 0.98)])
    from scipy.optimize import minimize
    p0 = minimize(lambda p: -lnp(p), p0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-9, fatol=1e-6)).x
    nw = 32
    start = p0 + rng.normal(0, 1, (nw, 5)) * np.array([1e-4, 1e-5, 1e-5, 0.01, 0.01])
    start[:, 3:] = np.clip(start[:, 3:], 0.001, 0.999)
    s = emcee.EnsembleSampler(nw, 5, lnp)
    s.run_mcmc(start, NSTEPS, progress=False)
    ch = s.get_chain(discard=NBURN, flat=True)
    d_med = float(np.median(ch[:, 0] ** 2))
    rows.append(dict(k=k, wave=v["wave"][k], d_lsq=d_lsq * M.PPM, d_post=d_med * M.PPM, shift=(d_med - d_lsq) * M.PPM,
                     u1_lsq=uu[0], u2_lsq=uu[1], secs=time.time() - t0))
    print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(f"{M.DIR}/sample166soss.csv", index=False)
sh = np.array([r["shift"] for r in rows])
print(f"posterior median minus least squares: mean {sh.mean():+.1f} +- {sh.std(ddof=1) / np.sqrt(len(sh)):.1f} ppm "
      f"(n {len(sh)}), median {np.median(sh):+.1f}")
