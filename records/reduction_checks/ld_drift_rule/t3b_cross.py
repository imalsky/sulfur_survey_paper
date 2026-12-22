"""Cross-instrument test over common wavelengths, survey-wide tilts, and the amplitude of each grid's difference."""
import sys

import numpy as np
from core import FILES, HERE, Fit, delta_u, dshape, grids, load
from scipy.stats import chi2

NB = 300
G = grids()
rng = np.random.default_rng(5)


def line(f, sel, w0):
    x = f.v.w - w0
    W = sel / f.eu[0] ** 2
    A = np.c_[np.ones_like(x), x]
    M = np.linalg.solve(A.T @ (A * W[:, None]), A.T * W)
    B = np.array([M @ (f.pu[0] * r).sum(1) for r in f.noise(NB, rng)])
    return M @ f.du[0], B.std(0)


def amplitude(f, dU):
    """Least-squares amplitude of a coefficient change dU [nb, 2] in the residuals, with a bootstrap error."""
    nb, nt = f.res.shape
    K, n = np.zeros((nb, nt)), 0.0
    for i in range(nb):
        ok = f.ok[i]
        t = f.t[ok]
        X = f.v.design(t, f.dep[i] * 1e-6, f.v.ld[i], f.r1[i])
        z = sum(dU[i, j] * dshape(f.v, t, f.dep[i] * 1e-6, f.v.ld[i], j) for j in (0, 1))
        z -= X @ (np.linalg.pinv(X) @ z)
        s2 = f.res[i][ok].var()
        K[i, ok] = z / s2
        n += z @ z / s2
    B = [(K * r).sum() / n for r in f.noise(NB, rng)]
    return (K * f.res).sum() / n, np.std(B)


if sys.argv[1] == "cross":
    fits = {k: Fit(load(k)) for k in [("WASP-107b_F444W", "nrcalong"), ("WASP-107b_G395H", "nrs2"), ("WASP-107b_F322W2", "nrcalong"),
                                      ("WASP-107b_G395H", "nrs1"), ("WASP-107b_SOSS", "order1")]}
    k = list(fits)
    for a, b in ((k[0], k[1]), (k[2], k[3]), (k[2], k[4])):
        va, vb = fits[a].v, fits[b].v
        lo, hi = max(va.wl[0], vb.wl[0]), min(va.wh[-1], vb.wh[-1])
        r = [line(fits[q], (fits[q].v.w > lo) & (fits[q].v.w < hi), 0.5 * (lo + hi)) for q in (a, b)]
        d = r[0][0] - r[1][0]
        e = np.hypot(r[0][1], r[1][1])
        W = [1 / x[1][1] ** 2 for x in r]
        m, em = (W[0] * r[0][0][1] + W[1] * r[1][0][1]) / sum(W), sum(W) ** -0.5
        print(f"{a} vs {b} {lo:.2f}-{hi:.2f} um: du1 tilt /um {r[0][0][1]:+.4f}+-{r[0][1][1]:.4f} and {r[1][0][1]:+.4f}+-{r[1][1][1]:.4f};"
              f" difference {d[1] / e[1]:+.1f} sigma, mean {m:+.4f}+-{em:.4f} ({m / em:+.1f}); du1 at centre {r[0][0][0]:+.4f}+-{r[0][1][0]:.4f}, {r[1][0][0]:+.4f}+-{r[1][1][0]:.4f}", flush=True)
    for q in k[:2]:  # du1 in 0.2 um steps, with bootstrap errors
        f = fits[q]
        W = 1 / f.eu[0] ** 2
        out = []
        for lo in np.arange(3.9, 5.05, 0.2):
            m = (f.v.w > lo) & (f.v.w < lo + 0.2)
            g = W * m / (W * m).sum()
            e = np.std([g @ (f.pu[0] * r).sum(1) for r in f.noise(150, rng)])
            out.append(f"{lo + 0.1:.1f}:{g @ f.du[0]:+.4f}+-{e:.4f}")
        print("  profile", q[0], " ".join(out), flush=True)
else:
    keys = sorted(FILES)
    for key in keys[int(sys.argv[2]) :: int(sys.argv[3])]:
        if key[1] == "order2" and "107" not in key[0]:
            continue
        f = Fit(load(key))
        g = G[key]
        W = 1 / f.eu[0] ** 2
        A = np.c_[np.ones_like(f.x), f.x]
        M = np.linalg.solve(A.T @ (A * W[:, None]), A.T * W)
        b, e = (M @ f.du[0])[1], np.std([(M @ (f.pu[0] * r).sum(1))[1] for r in f.noise(NB, rng)])
        s = f"{key[0]:19s}{key[1]:9s}{g['star'][0]:5d} beta {b:+.4f}+-{e:.4f} ({b / e:+.1f})"
        for n in ("stagger", "kurucz_tri"):
            if n not in g or "mps1_tri" not in g or key[0].startswith("GJ3470"):
                continue
            dU = delta_u(g, n)
            a1, e1 = amplitude(f, dU)
            a2, e2 = amplitude(f, dU - (W[:, None] * dU).sum(0) / W.sum())
            s += f" | {n[:4]} A {a1:+.2f}+-{e1:.2f} shape-only {a2:+.2f}+-{e2:.2f}"
        print(s, flush=True)
