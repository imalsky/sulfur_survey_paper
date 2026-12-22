"""Is the drift of du1 limb darkening? Pieces of the transit, halves, baselines, masks, white light, overlaps."""
import sys

import batman
import numpy as np
from core import CONTROL, FLAGGED, OTHER, Fit, dshape, load
from scipy.stats import chi2

NB = 400
WIDEN_MIN = 10.0


def tilt(f, j=0, rng=None, sel=None, per_um=False):
    """alpha, beta of du_j, their block-bootstrap errors and the white-noise error of beta."""
    x = f.x if not per_um else f.v.w - f.v.w[sel].mean()
    m = np.ones(len(x), bool) if sel is None else sel
    W = m / f.eu[j] ** 2
    A = np.c_[np.ones_like(x), x]
    G = np.linalg.solve(A.T @ (A * W[:, None]), A.T * W)
    B = np.array([G @ (f.pu[j] * r).sum(1) for r in f.noise(NB, rng)])
    return G @ f.du[j], B.std(0), np.sqrt(((G**2) @ f.eu[j] ** 2))


def pieces(f, windows, rng):
    """beta of du1 fitted separately in each time window, depth and baseline shared; covariance by block bootstrap."""
    v, t = f.v, f.t
    nb, n = len(v.w), len(windows)
    P, e = np.zeros((n, nb, len(t))), np.zeros((n, nb))
    for i in range(nb):
        ok = f.ok[i]
        tt = t[ok]
        X = v.design(tt, f.dep[i] * 1e-6, v.ld[i], f.r1[i])
        z = dshape(v, tt, f.dep[i] * 1e-6, v.ld[i], 0)
        Q = np.linalg.pinv(np.c_[X, np.array([z * w[ok] for w in windows]).T])[X.shape[1]:]
        P[:, i, ok] = Q
        e[:, i] = np.sqrt((Q**2).sum(1)) * f.res[i][ok].std()
    A = np.c_[np.ones_like(f.x), f.x]
    G = [np.linalg.solve(A.T @ (A / e[k][:, None] ** 2), A.T / e[k] ** 2) for k in range(n)]
    est = lambda r: np.array([(G[k] @ (P[k] * r).sum(1))[1] for k in range(n)])  # noqa: E731
    b = est(f.res)
    C = np.cov(np.array([est(r) for r in f.noise(NB, rng)]).T)
    Ci = np.linalg.inv(C)
    o = np.ones(n)
    m = (o @ Ci @ b) / (o @ Ci @ o)
    c2 = (b - m) @ Ci @ (b - m)
    return b, np.sqrt(np.diag(C)), chi2.sf(c2, n - 1)


def white_orbit(v, rng, free_orbit):
    """Common du1 from the white light, with the orbit held or with a, inc and t0 free; the orbit is moved in place."""
    k = v.keep
    t = v.tall[k] - v.toff
    y = v.fwall[k]
    y = y / np.nanmedian(y)
    ok = np.isfinite(y)
    t, y = t[ok], y[ok]
    r1 = v.fit1(t, y, v.ldw, True)["r1"] if v.ramp else None
    u, dep, tot = np.array(v.ldw, float), v.p["rp"] ** 2, 0.0
    for _ in range(4):
        X = [v.design(t, dep, u, r1), dshape(v, t, dep, u, 0)[:, None]]
        if free_orbit:
            for q, h in (("a", 0.01), ("inc", 0.01), ("t0", 1e-5)):
                o = v.p[q]
                f = []
                for s in (1, -1):
                    v.p[q] = o + s * h
                    v._c = {}
                    f.append(1 - v.shape(t, np.sqrt(dep), u))
                v.p[q] = o
                v._c = {}
                X.append(((f[0] - f[1]) / (2 * h))[:, None])
        X = np.hstack(X)
        P = np.linalg.pinv(X)
        b = P @ y
        nx = X.shape[1] - (4 if free_orbit else 1)
        dep, tot = dep + b[0] / b[1], tot + b[nx]
        u = u + [b[nx], 0]
        if free_orbit:
            for i, q in enumerate(("a", "inc", "t0")):
                v.p[q] += b[nx + 1 + i]
                if q == "inc" and v.p[q] > 90:
                    v.p[q] = 180 - v.p[q]
            v._c = {}
    r = y - X @ b
    n = max(1, round(15 / (np.median(np.diff(t)) * 1440)))
    B = []
    for _ in range(NB):
        st = rng.integers(0, len(t) - n + 1, int(np.ceil(len(t) / n)))
        B.append(P[nx] @ r[(st[:, None] + np.arange(n)).ravel()[: len(t)]])
    return tot, np.std(B)


def contacts(v):
    """T1, T2, T3, T4 in the light curve's time, days."""
    p = v.p
    b = p["a"] * np.cos(np.radians(p["inc"]))
    h = [p["per"] / np.pi * np.arcsin(np.sqrt((1 + s * p["rp"]) ** 2 - b**2) / p["a"] / np.sin(np.radians(p["inc"]))) / 2 * 1 for s in (1, -1)]
    return p["t0"] - h[0], p["t0"] - h[1], p["t0"] + h[1], p["t0"] + h[0]


keys = FLAGGED + OTHER + CONTROL
for key in keys[int(sys.argv[1]) :: int(sys.argv[2])]:
    rng = np.random.default_rng(3)
    v = load(key)
    f = Fit(v)
    ab, eb, ew = tilt(f, 0, rng)
    s = [f"{key[0]} {key[1]}: du1 alpha {ab[0]:+.4f}+-{eb[0]:.4f} beta {ab[1]:+.4f}+-{eb[1]:.4f} (white {ew[1]:.4f}; {ab[1] / eb[1]:+.1f} honest sigma)"]
    q, eq, _ = tilt(f, 1, rng)
    s.append(f"  du2 instead: alpha {q[0]:+.4f}+-{eq[0]:.4f} beta {q[1]:+.4f}+-{eq[1]:.4f}")
    t, t0 = f.t, v.p["t0"]
    T = contacts(v)
    pad = 2 / 1440
    w4 = [t < T[1] + pad, (t >= T[1] + pad) & (t < t0), (t >= t0) & (t < T[2] - pad), t >= T[2] - pad]
    b, e, pv = pieces(f, [t < t0, t >= t0], rng)
    s.append("  halves   " + " ".join(f"{a:+.4f}+-{c:.4f}" for a, c in zip(b, e)) + f"  p(equal) {pv:.3f}")
    n_in = [int((w & (t > T[0]) & (t < T[3])).sum()) for w in w4]
    w4 = [w for w, c in zip(w4, n_in) if c > 0]  # a masked spot can empty a piece
    b, e, pv = pieces(f, w4, rng)
    s.append("  in/f1/f2/eg " + " ".join(f"{a:+.4f}+-{c:.4f}" for a, c in zip(b, e)) + f"  p(equal) {pv:.3f}  points {n_in}")
    var = {"quad": dict(quad=True)}
    if not v.ramp:
        var["ramp"] = dict(ramp=True)
    trim = v.keep & ((v.tall - v.tall[v.keep][0]) * 1440 > 30)
    var["trim30"] = dict(keep=trim)
    inside = [c for c in v.p["clip"] if c[0] not in (0, None)]
    wide = v.keep.copy()
    cad = np.median(np.diff(v.tall)) * 1440
    n = round(WIDEN_MIN / cad)
    for c in inside:
        wide[max(0, c[0] - n) : c[1] + n] = False
    if inside:
        var["mask+10"] = dict(keep=wide)
    for name, kw in var.items():
        g = Fit(v, **kw)
        a2, e2, _ = tilt(g, 0, rng)
        s.append(f"  {name:8s} beta {a2[1]:+.4f}+-{e2[1]:.4f}")
    d, e = white_orbit(v, rng, False)
    p0 = dict(v.p)
    d2, e2 = white_orbit(v, rng, True)
    g = Fit(v, ld=v.ld + np.array([d2, 0]))
    a3, e3, _ = tilt(g, 0, rng)
    s.append(f"  white du1 orbit held {d:+.4f}+-{e:.4f}; orbit free {d2:+.4f}+-{e2:.4f} (a {p0['a']:.3f}->{v.p['a']:.3f} inc {p0['inc']:.2f}->{v.p['inc']:.2f});"
             f" with that orbit beta {a3[1]:+.4f}+-{e3[1]:.4f}")
    print("\n".join(s), flush=True)
