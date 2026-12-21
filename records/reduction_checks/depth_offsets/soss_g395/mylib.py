"""Fit variants on the base pickles (our Stage 4 pub light curves); least squares, Eureka!-like model.

flux = batman quadratic(orbit, u) * (c0 + c1 (t - tmean) [+ sum_j k_j reg_j])
LD held per channel, or u1, u2 free in [0, 1] (the U(0,1) priors Mayo et al. 2025 state; least squares only).
"""
import pickle

import batman
import numpy as np
from scipy.optimize import least_squares

PPM = 1e6
DIR = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/soss_g395"


def load(t, d):
    return pickle.load(open(f"{DIR}/base_{t}_{d}.pkl", "rb"))


def fit_channel(time, flux, err, mask, orbit, u, clip=(), slope=True, regs=None):
    good = np.isfinite(flux) & np.logical_not(mask) & np.isfinite(err) & (err > 0)
    for a, b in clip:
        good[a:b] = False
    t, f, e = time[good], flux[good], err[good]
    med = np.median(f)
    f, e = f / med, e / med
    R = None if regs is None else [r[good] - np.mean(r[good]) for r in regs]
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    free_ld = isinstance(u, tuple) and isinstance(u[0], str)
    u0 = np.asarray(u[1] if free_ld else u, float)
    q.rp, q.limb_dark = 0.1, "quadratic"
    q.u = list(np.clip(u0, 0.001, 0.999)) if free_ld else list(u0)
    m = batman.TransitModel(q, t)
    tm = t.mean()
    x0, lb, ub = [0.1, 1.0], [0.0, 0.5], [0.5, 1.5]
    if slope:
        x0, lb, ub = x0 + [0.0], lb + [-1.0], ub + [1.0]
    nr = 0 if R is None else len(R)
    x0, lb, ub = x0 + [0.0] * nr, lb + [-10.0] * nr, ub + [10.0] * nr
    if free_ld:
        x0, lb, ub = x0 + list(np.clip(u0, 0.001, 0.999)), lb + [0.0, 0.0], ub + [1.0, 1.0]
    k0 = 3 if slope else 2

    def model(p):
        q.rp = p[0]
        if free_ld:
            q.u = [p[-2], p[-1]]
        base = p[1] + (p[2] * (t - tm) if slope else 0.0)
        for j in range(nr):
            base = base + p[k0 + j] * R[j]
        return m.light_curve(q) * base

    sol = least_squares(lambda p: (model(p) - f) / e, x0, bounds=(lb, ub), x_scale="jac", xtol=1e-12, ftol=1e-12,
                        gtol=1e-12, max_nfev=20000)
    uu = (sol.x[-2], sol.x[-1]) if free_ld else tuple(u0)
    return sol.x[0] ** 2, uu


def fit_all(v, orbit=None, ld=None, clip=None, slope=True, regs=None):
    """ld: None (production Stage 4 coefficients), an (n, 2) array, or 'free' (start at production)."""
    orbit = v["orbit"] if orbit is None else orbit
    clip = v["clip"] if clip is None else clip
    out = []
    for k in range(len(v["flux"])):
        if ld is None:
            u = v["ld"][k]
        elif isinstance(ld, str):
            u = ("free", v["ld"][k])
        else:
            u = ld[k]
        out.append(fit_channel(v["time"], v["flux"][k], v["err"][k], v["mask"][k], orbit, u, clip, slope, regs))
    return np.array([o[0] for o in out]), np.array([o[1] for o in out])


def bar_offset(d, v):
    s = np.hypot(v["e_ours"], v["e_pub"])
    w = 1 / s**2
    return float(np.sum(w * (d - v["d_pub"])) / np.sum(w) * PPM)


def delta(d_new, d_base, v):
    """Pass-bar weighted mean change (ppm); error = weighted scatter of the per-bin change / sqrt(n); median change."""
    s = np.hypot(v["e_ours"], v["e_pub"])
    w = 1 / s**2
    dd = d_new - d_base
    m = np.sum(w * dd) / np.sum(w)
    sc = np.sqrt(np.sum(w * (dd - m) ** 2) / np.sum(w))
    return float(m * PPM), float(sc / np.sqrt(len(dd)) * PPM), float(np.median(dd) * PPM)


def inc_from_b(a, b):
    return float(np.degrees(np.arccos(b / a)))
