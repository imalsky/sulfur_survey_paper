"""Early minus late depth and k with the halves' time shift in the model and errors from blocks of time.

The early readings are centred before the ramp's middle and the late ones after it, so their difference holds the time
derivative of the light curve. Here each bin's fit has that derivative as a term, and the error is a circular block bootstrap of the
residuals, the same blocks in every bin. Run from the survey folder, with the out/ folder of run.py beside this file.
"""

import sys
from pathlib import Path

import batman
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import tilt as T
from tilt import lc

DT_S = 5.0  # step of the time derivative
N_BOOT = 2000
SETS = {
    ("WASP-39b", "fit bins"): (here / "out", "WASP-39b_nrs1_"),
    ("WASP-39b", "0.1 um"): (here / "out", "WASP-39b_nrs1_"),
    ("HAT-P-1b", "fit bins"): (T.OLD / "out2", "HAT-P-1b_nrs1_"),
    ("WASP-107b", "0.1 um"): (T.OLD / "out", ""),
}


def light(planet, v, centre, ratio, shift_s=0.0):
    p = batman.TransitParams()
    p.t0, p.per, p.ecc, p.w, p.a, p.inc, p.limb_dark = 0.0, T.VISITS[planet][1], 0.0, 90.0, v.orbit["a_rs"], v.orbit["inc"], "quadratic"
    p.u, p.rp = [float(np.interp(centre, v.ld_wave_um, v.ld[:, i])) for i in (0, 1)], ratio
    return batman.TransitModel(p, v.time_day + shift_s / 86400).light_curve(p)


def fit_all(planet, v, curves, edges, shift, quad=False):
    """Depth of each bin's difference, its residuals, the rows of the estimator, and the fitted shift of the halves in s."""
    first, rp, t = T.VISITS[planet][3], v.orbit["rp"], v.time_day
    y, res, est, use_all, lag = [], [], [], [], []
    for centre, curve in zip((edges[1:] + edges[:-1]) / 2, curves, strict=True):
        m = light(planet, v, centre, rp)
        cols = [np.ones_like(t), t, (light(planet, v, centre, rp * lc.DEPTH_STEP) - m) / (rp**2 * (lc.DEPTH_STEP**2 - 1))]
        if first is not None:
            cols.append((np.arange(t.size) >= first).astype(float))
        if quad:
            cols.append(t**2)
        if shift:
            cols.append((light(planet, v, centre, rp, DT_S) - light(planet, v, centre, rp, -DT_S)) / (2 * DT_S))
        X, use = np.array(cols).T, v.kept & np.isfinite(curve)
        for _ in range(3):
            c = np.linalg.lstsq(X[use], curve[use], rcond=None)[0]
            r = curve - X @ c
            use = use & (abs(r) < lc.CLIP_SIGMA * lc.MAD_TO_SIGMA * np.median(abs(r[use])))
        A = np.zeros((len(cols), t.size))
        A[:, use] = np.linalg.pinv(X[use])
        y.append(c[2]), res.append(np.where(use, r, 0)), est.append(A[2]), use_all.append(use), lag.append(c[-1] if shift else 0)
    return 1e6 * np.array(y), np.array(res), 1e6 * np.array(est), np.array(lag)


def blocks(res, est, length, rng):
    """Depth errors [draw, bin] from the residuals' blocks, drawn from the integrations kept in every bin."""
    good = np.flatnonzero((res != 0).mean(0) > 0.5)
    n = len(good)
    out = []
    for _ in range(N_BOOT):
        s = rng.integers(n, size=-(-n // length))
        i = good[((s[:, None] + np.arange(length)).ravel() % n)[:n]]
        out.append((est[:, good] * res[:, i]).sum(1))
    return np.array(out)


got = {}
for (planet, name), (folder, tag) in SETS.items():
    v, s, edges = T.load(planet), T.read(folder, tag), T.edges_of(planet)[name]
    depth, _ = T.depths(planet, v, lc.binned(v, v.flux, edges), edges, False)
    x = T.level(v, v.flux, edges)
    d = lc.binned(v, s["early"], edges) - lc.binned(v, s["late"], edges)
    print(f"{planet} {name}, {len(x)} bins, {v.time_day.size} integrations of {np.median(np.diff(v.time_day)) * 86400:.0f} s, depth {depth.mean():.0f} ppm")
    for label, shift, quad in (("no shift", False, False), ("time shift", True, False), ("time shift, quadratic baseline", True, True)):
        y, res, est, lag = fit_all(planet, v, d, edges, shift, quad)
        white = np.sqrt((res**2).sum(1) / ((res != 0).sum(1) - 5)) * np.sqrt((est**2).sum(1))
        w = white**-2
        z = T.LAW * (x - (w * x).sum() / w.sum()) * depth
        mean, slope = (lambda a: (a * w).sum(-1) / w.sum()), (lambda a: (a * w * z).sum(-1) / (w * z * z).sum())
        rng = np.random.default_rng(1)
        e = {n: blocks(res, est, n, rng) for n in (1, 20, 50)}
        em, ek = [mean(b).std() for b in e.values()], [slope(b).std() for b in e.values()]
        far = np.argsort(x)[2:]
        w2 = w[far]
        z2 = T.LAW * (x[far] - (w2 * x[far]).sum() / w2.sum()) * depth[far]
        k2 = lambda a: (a[..., far] * w2 * z2).sum(-1) / (w2 * z2 * z2).sum()
        e2 = max(k2(b).std() for b in e.values())
        got[planet, name, label] = mean(y), max(em), slope(y), max(ek), k2(y), e2, mean(y) / depth.mean() * 100
        print(
            f"   {label}: mean {mean(y):+.0f} +- {em[0]:.0f}, {em[1]:.0f}, {em[2]:.0f} ppm (blocks of 1, 20, 50); k {slope(y):+.2f} +- {ek[0]:.2f}, {ek[1]:.2f}, {ek[2]:.2f};"
            f" without the 2 faintest k {k2(y):+.2f} +- {e2:.2f}; halves apart by {np.sum(lag * w) / w.sum():+.1f} s"
        )
for label in ("no shift", "time shift", "time shift, quadratic baseline"):
    for text, i in (("k", 2), ("k without the 2 faintest bins", 4)):
        k, e = np.array([got[p, n, label][i : i + 2] for p, n in (("WASP-39b", "fit bins"), ("HAT-P-1b", "fit bins"), ("WASP-107b", "0.1 um"))]).T
        w = e**-2
        m, s = (k * w).sum() / w.sum(), w.sum() ** -0.5
        print(f"three visits, {label}, {text}: {m:.2f} +- {s:.2f} (largest of the errors), chi2 {((k - m) ** 2 * w).sum():.1f} for 2; sigma from 0, 0.5, 1: {m / s:.1f} {(m - 0.5) / s:.1f} {(m - 1) / s:.1f}")
