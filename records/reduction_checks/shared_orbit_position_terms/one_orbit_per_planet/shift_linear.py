"""Move a finished run's posterior to changed depths or errors by reweighting its rows (vulcan-retrieval root, JAX_PLATFORMS=cpu).

    shift.py PLANET [CHANGES.csv]      PLANET as wasp96b; without a file, prints the bins and checks the baseline

CHANGES.csv has a header and the columns group,wl_lo,wl_hi,dppm,escale: the change of the transit depth in ppm and the factor on its
error, for the bins that change (inf drops a bin). Edges must match a bin of the run to 1e-5 um. Shifts are against the corrected
posterior, in its standard deviations. The survey's rule for trusting them: at least 500 effective rows and 20 % of the run's, k at most 0.7.
"""
import csv
import sys
from argparse import Namespace

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
import spotcube
from correct import smooth
from hfit import conditional

FINAL = {"wasp96b", "toi1130b", "wasp166b"}
PAR = {"O/H": "lnZ", "C/O": "c_o", "S/O": "s_o", "Kzz": "lnKzz"}
SEED, BOOT, TOL = 0, 300, 1e-5


def ess(w):
    return 1 / (w**2).sum()


planet = sys.argv[1]
import os; name = os.environ["RUN"]
run, old = spotcube.load(name, Namespace(data=None, add=[], soss=False))
d0, s0, o = run.d.copy(), run.sig.copy(), run.obs


base = conditional(run)[0]


def weights(d, s):
    run.d, run.sig = d, s
    raw = np.log(run.iw) + conditional(run)[0] - base
    ok = np.isfinite(raw)
    lw, k = smooth(raw[ok])
    w = np.zeros(len(raw))
    w[ok] = np.exp(lw)
    return w, k


w0, k0 = weights(d0, s0)
print(f"{planet}: rows {len(w0)}, effective {ess(run.iw):.0f} in the run (no opacity or data correction applied), k {k0:.2f}")
if len(sys.argv) == 2:
    for g in run.groups:
        q = run.g == g
        print(f"  {g}: {q.sum()} bins {o['wl_lo'][q].min():.4f}-{o['wl_hi'][q].max():.4f} um, median error {np.median(s0[q]) * 1e6:.0f} ppm")
    raise SystemExit
d, s, n = d0.copy(), s0.copy(), 0
for r in csv.DictReader(open(sys.argv[2])):
    q = (run.g == r["group"]) & (np.abs(o["wl_lo"] - float(r["wl_lo"])) < TOL) & (np.abs(o["wl_hi"] - float(r["wl_hi"])) < TOL)
    if q.sum() != 1:
        print("  not a bin of this run:", r["group"], r["wl_lo"], r["wl_hi"])
        continue
    d[q] += float(r["dppm"]) * 1e-6
    s[q] *= float(r["escale"])
    n += 1
w = run.iw / run.iw.sum()
for lam in (0.02, 0.05, 0.1, 0.2):
    r = {}
    for sg in (1, -1):
        run.d, run.sig = d0 + sg * lam * (d - d0), s0
        r[sg] = conditional(run)[0]
    dl = (r[1] - r[-1]) / 2 / lam
    ok = np.isfinite(dl)
    w2 = np.where(ok, w, 0); w2 /= w2.sum(); dl = np.where(ok, dl, 0)
    out = []
    for lab, p in PAR.items():
        x = run.th[:, run.names.index(p)]
        m = w2 @ x; sd = np.sqrt(w2 @ (x - m) ** 2)
        g = (x - m) * (dl - w2 @ dl)
        se = np.sqrt((w2**2) @ (g - w2 @ g) ** 2)
        out.append(f"{lab} {w2 @ g / sd:+.2f}+-{se / sd:.2f}")
    print(f"  linear, step {lam}: sd of dlnL {np.sqrt(w2 @ (dl - w2 @ dl) ** 2):.2f} |", ", ".join(out))
