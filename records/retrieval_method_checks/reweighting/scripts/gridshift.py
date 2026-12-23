"""Shift of a run's posterior when the photolysis grid is finer, from rows solved on both grids: gridshift.py NAME ..."""
import sys
from pathlib import Path

import numpy as np
from argparse import Namespace
import spotcube
import spotprior as Q
from scipy.special import logsumexp

for name in sys.argv[1:]:
    run, _ = spotcube.load(name, Namespace(data=None, add=[], soss=False))
    z = [np.load(f) for f in sorted(Path("gridpairs").glob(f"{name}.cpu.*.npz"))]
    if name == sys.argv[1]:
        print({k: z[0][k].shape for k in z[0].files})
    pick, mu, ok = np.concatenate([i["pick"] for i in z]), np.concatenate([i["mu"] for i in z]), np.concatenate([i["ok"] for i in z])
    good = ok.reshape(len(ok), -1).all(1) & np.isfinite(mu).all((1, 2))
    pick, mu = pick[good], mu[good]
    h = run.h[pick]
    ll = []
    for g in (0, 1):  # the same d ln depth / d lnR0 on both grids
        run.mu, run.h = mu[:, g], h
        ll.append(run.fixed(np.ones(len(run.d))))
    th = run.th[pick]
    d = ll[1] - ll[0]
    print(f"{name}: {len(pick)} pairs, |mean change| {1e6 * np.abs((mu[:, 1] - mu[:, 0]).mean(0)).mean():.1f} ppm, d ln L median {np.median(d):+.2f}, sd {d.std():.2f}")
    print("   ", {k: round(float(np.quantile(d, q)), 2) for k, q in (("5 %", 0.05), ("95 %", 0.95))})
    rng = np.random.default_rng(1)
    for pw, lab in ((None, "pick as posterior draws"),):
        w0 = np.full(len(d), 1 / len(d))
        w1 = np.exp(d - logsumexp(d))
        out = []
        for k in ("lnZ", "c_o", "s_o", "lnKzz", "Tirr"):
            v = th[:, run.names.index(k)]
            sd = v.std()
            b = []
            for _ in range(200):
                i = rng.integers(len(d), size=len(d))
                b.append((w1[i] @ v[i] / w1[i].sum() - v[i].mean()) / sd)
            out.append(f"{k} {(w1 @ v - v.mean()) / sd:+.2f}+-{np.std(b):.2f}")
        print("   ", lab, "ESS %.0f" % (1 / (w1**2).sum()), ", ".join(out))
