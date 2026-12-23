"""The bin that holds the He I 1.0833 um triplet, which the model lacks: its residual, and the posterior without it.

    python helium.py NAME ...
"""
import sys
from argparse import Namespace
from pathlib import Path

import numpy as np
import spotcube
import spotprior as Q
from hfit import conditional
from scipy.special import logsumexp

HE = 1.0833  # um, vacuum
for name in sys.argv[1:]:
    run, old = spotcube.load(name, Namespace(data=Path("newdata_est"), add=[], soss=True))
    wl, lo, hi = (run.obs[k] for k in ("wl", "wl_lo", "wl_hi"))
    b = np.flatnonzero((lo < HE) & (hi > HE) & (run.g == "NIRISS"))
    if not len(b):
        print(name, "no bin at 1.083 um"); continue
    b = b[0]
    one = np.ones(len(run.d))
    out = {}
    for lab in ("all bins", "without it"):
        s = run.sig.copy()
        if lab != "all bins":
            run.sig = np.where(np.arange(len(s)) == b, 1.0, s)
        lw = np.log(run.iw) + run.fixed(one) - old
        w = np.exp(lw - logsumexp(lw))
        out[lab] = (w, {k: Q.quant(g(run.th[:, run.names.index(n)]), w) for k, (n, g) in Q.VALUE.items()}, {n: (w @ run.th[:, run.names.index(n)], np.sqrt(w @ run.th[:, run.names.index(n)] ** 2 - (w @ run.th[:, run.names.index(n)]) ** 2)) for n in ("lnZ", "c_o", "s_o", "lnKzz", "Tirr")})
        if lab != "all bins":  # the posterior mean model of the other bins against this one
            q = run.g == run.ref
            t = [run.group_terms(g, one[run.g == g], np.zeros(len(run.mu))) for g in run.groups]
            dx = sum(k[1] for k in t) / sum(k[2] for k in t)
            m = np.exp(2 * dx)[:, None] * (run.mu + dx[:, None] * run.h)
            pred, sd = w @ m[:, b], np.sqrt(w @ (m[:, b] - w @ m[:, b]) ** 2)
            near = [j for j in (b - 2, b - 1, b + 1, b + 2) if j >= 0]
            print(f"{name}: bin {lo[b]:.4f}-{hi[b]:.4f} um, data minus model {1e6 * (run.d[b] - pred):+.0f} +- {1e6 * s[b]:.0f} ppm (model spread {1e6 * sd:.0f}), {(run.d[b] - pred) / s[b]:+.1f} sigma; neighbours " + " ".join(f"{(run.d[j] - w @ m[:, j]) / s[j]:+.1f}" for j in near))
        run.sig = s
    (w0, q0, m0), (w1, q1, m1) = out.values()
    print("   ESS %.0f -> %.0f; shifts without it, sigma: " % (1 / (w0**2).sum(), 1 / (w1**2).sum()) + ", ".join(f"{k} {(m1[k][0] - m0[k][0]) / m0[k][1]:+.2f}" for k in m0))
