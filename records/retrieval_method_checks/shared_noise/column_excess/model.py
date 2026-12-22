"""Tests 1 and 3 with the native spectrum: line structure at column scale, absorbers, shift, stretch, flux weighting, other pipelines' bins."""
import sys, glob
import numpy as np, pandas as pd
import cl
from colscale import hp
SN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise"
n = np.load(cl.X + "native.npz"); r = np.load(SN + "/reweight/resid_F322W2.npz"); q = np.load(cl.X + "depth_HD189733b.npz")
o = np.argsort(n["wl"]); wl = n["wl"][o]; base = n["base"][o]; lo, hi, y, C, A = (r[k] for k in ("lo", "hi", "y", "C", "A")); Ci = np.linalg.inv(C)
fine = np.linspace(2.40, 4.05, 33001)
def binit(v, lo=lo, hi=hi, w=None):
    f = np.interp(fine, wl, v); w = np.ones_like(fine) if w is None else w
    return np.array([(f * w)[(fine >= a) & (fine < b)].sum() / w[(fine >= a) & (fine < b)].sum() for a, b in zip(lo, hi)])
print("binning against the run's, sd of the difference after an offset: %.2f ppm" % ((binit(base) - n["mu"][0][:len(lo)]).std() * 1e6))
def chi(y, A): z = y - A @ np.linalg.solve(A.T @ Ci @ A, A.T @ Ci @ y); return z @ Ci @ z
one, pcs = A[:, :1], A
m = np.interp(q["wave"], wl, base); e = hp(m, 20); print("E2 native model at column scale: hp sd %.0f ppm = %.0f ppm2 (excess 9300); r with the column depths %+.3f; lag 1 %.2f" % (e.std() * 1e6, e.var() * 1e12, np.corrcoef(e, hp(q["full"], 20))[0, 1], np.corrcoef(e[1:], e[:-1])[0, 1]))
T = {}
for k in n["mol"]:
    if "d_" + str(k) in n: T["+" + str(k)] = binit(n["d_" + str(k)][o]) - binit(base)
fl = np.interp(fine, q["wave"], q["counts"]); T["flux weighting"] = binit(base, w=fl) - binit(base)
s = np.interp(fine, wl, base)
T["shift 1 nm"] = binit(np.interp(wl - 1e-3, wl, base)) - binit(base); T["stretch 0.1%"] = binit(np.interp(wl - 1e-3 * (wl - 3.2), wl, base)) - binit(base)
res = np.random.default_rng(1); c0, c1 = chi(y, one), chi(y, pcs); L = np.linalg.cholesky(C)
sig = [(k, v) for k, v in T.items() if v.std() > 1e-9]
print(f"3a-c: chi2 {c0:.1f} (offset), {c1:.1f} (+12 PCs); drop for one more column, its amplitude and error")
rows = []
for k, v in sig:
    G = np.hstack([one, v[:, None]]); H = np.hstack([pcs, v[:, None]]); cov = np.linalg.inv(G.T @ Ci @ G); b = cov @ G.T @ Ci @ y; ch = np.linalg.inv(H.T @ Ci @ H); bh = ch @ H.T @ Ci @ y
    rows.append((c0 - chi(y, G), c1 - chi(y, H), k, v.std() * 1e6, b[1], cov[1, 1] ** .5, bh[-1], ch[-1, -1] ** .5))
for x in sorted(rows, key=lambda x: -x[1]): print("   %-14s template sd %5.1f ppm; offset only: drop %5.1f, amplitude %+.2f +- %.2f; with PCs: drop %5.1f, amplitude %+.2f +- %.2f" % (x[2], x[3], x[0], x[4], x[5], x[1], x[6], x[7]))
mx = []
for _ in range(2000):
    yy = L @ res.standard_normal(len(y)); a0 = chi(yy, pcs); mx.append(max(a0 - chi(yy, np.hstack([pcs, v[:, None]])) for _, v in sig))
print("   best of %d templates on pure noise: median %.1f, 95 %% %.1f" % (len(sig), np.median(mx), np.percentile(mx, 95)))
