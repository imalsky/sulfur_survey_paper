"""Move a finished run to the published error matrix (Holmberg & Madhusudhan 2023): covshift.py RUNKEY LCNAME [GROUP=DET[+DET] ...]

The matrix of a group is its quoted errors times the correlation of its light-curve residuals (hm/NAME_DET.npz). DET holds NAME:DET.
"""
import sys
from argparse import Namespace
import numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
import spotcube
from correct import smooth
from hfit import conditional
HM = "hms/"
name, maps = sys.argv[1], [a.split("=") for a in sys.argv[2:]]
run, old = spotcube.load(name, Namespace(data=None, add=[], soss=False)); o = run.obs
wl = (o["wl_lo"] + o["wl_hi"]) / 2; n = len(wl); R = np.eye(n)
for g, dets in maps:
    for det in dets.split("+"):
        z = np.load(HM + det.replace(":", "_") + ".npz"); q = np.flatnonzero(run.g == g)
        q = q[(wl[q] > z["wl"].min() - .02) & (wl[q] < z["wl"].max() + .02)]; q = np.array([i for i in q if not np.any(R[i, np.arange(n) != i])])
        j = np.array([np.argmin(abs(z["wl"] - w)) for w in wl[q]]); off = abs(z["wl"][j] - wl[q]) / wl[q]
        assert len(set(j)) == len(j) and off.max() < 0.004, (g, det, off.max(), len(j) - len(set(j)))
        R[np.ix_(q, q)] = z["C"][np.ix_(j, j)]
        print(f"  {g} {det}: {len(q)} bins, mean correlation {z['C'][np.ix_(j, j)][np.triu_indices(len(j), 1)].mean():+.3f}")
base = run.group_terms
def terms(g, eps, x0, R=R):
    q = (run.g == g) & np.isfinite(run.sig); eps = eps[q[run.g == g]]; C = R[np.ix_(q, q)] * np.outer(run.sig[q], run.sig[q]); W = np.linalg.inv(np.linalg.cholesky(C)).T
    e = np.exp(2 * x0)[..., None] * eps; m = e * (run.mu[..., q] + x0[..., None] * run.h[..., q]); t = (2 * m + e * run.h[..., q]) @ W; r = (run.d[q] - m) @ W; v = np.ones(q.sum()) @ W
    rr, rt, tt = (r * r).sum(-1), (r * t).sum(-1), (t * t).sum(-1)
    if g == run.ref: return rr, rt, tt, None
    B = v @ v; a, b = r @ v / B, t @ v / B; return rr - B * a * a, rt - B * a * b, tt - B * b * b, (a, b, B)
def ess(w): return 1 / (w**2).sum()
def weights(fn):
    run.group_terms = fn; raw = np.log(run.iw) + conditional(run)[0] - old; ok = np.isfinite(raw); lw, k = smooth(raw[ok]); w = np.zeros(len(raw)); w[ok] = np.exp(lw); return w, k
w0, k0 = weights(base); wi, _ = weights(lambda g, e, x: terms(g, e, x, np.eye(n)))
assert np.allclose(w0, wi, rtol=1e-6, atol=1e-12)
w, k = weights(terms); kept = ess(w) / ess(run.iw)
print(f"{name}: effective rows {ess(run.iw):.0f} in the run, {ess(w0):.0f} corrected, {ess(w):.0f} with the matrix ({kept:.2f}), k {k:.2f}: {'passes' if ess(w) >= 500 and kept >= .2 and k <= .7 else 'FAILS'} the rule")
j = np.random.default_rng(0).integers(0, len(w), (300, len(w)))
for lab, p in {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz"}.items():
    x = run.th[:, run.names.index(p)]; m = w0 @ x; sd = np.sqrt(w0 @ (x - m) ** 2); m1 = w @ x
    b = np.std([(w[i] @ x[i]) / w[i].sum() - (w0[i] @ x[i]) / w0[i].sum() for i in j]) / sd
    print(f"  {lab}: {(m1 - m) / sd:+.2f} +- {b:.2f} sigma, width x{np.sqrt(w @ (x - m1) ** 2) / sd:.2f}")
