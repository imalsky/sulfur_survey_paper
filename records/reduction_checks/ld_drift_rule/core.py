"""Shared pieces of the limb-darkening rule test: linear fits of every science bin of a detector, and block noise."""
import pickle
import sys

sys.path.insert(0, "/home/imalsky/tmp/advice_b")
import numpy as np
import pandas as pd
from lib import D as DATA
from lib import V, visits

HERE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ld_rule"
H = 0.02  # step of the finite difference in u
BLOCK_MIN = 15.0  # block length of the noise resampling, minutes
FLAGGED = [("WASP-80b_F322W2", "nrcalong"), ("WASP-80b_F444W", "nrcalong"), ("WASP-107b_SOSS", "order1"),
           ("WASP-107b_G395H", "nrs2"), ("WASP-107b_F444W", "nrcalong")]
OTHER = [("WASP-80b_MIRI_LRS", "mirimage"), ("WASP-107b_F322W2", "nrcalong"), ("WASP-107b_G395H", "nrs1"),
         ("WASP-107b_SOSS", "order2"), ("WASP-107b_MIRI_LRS", "mirimage")]
CONTROL = [("WASP-15b", "nrs1"), ("WASP-15b", "nrs2"), ("HD209458b_F322W2", "nrcalong"), ("HD209458b_F444W", "nrcalong"),
           ("HD189733b_F322W2", "nrcalong"), ("HD189733b_F444W", "nrcalong")]
FILES = {(t, d): f for t, d, f in visits()}


def load(key):
    return V(*key, FILES[key])


def survey(v):
    """Survey depth and error (ppm) of each science bin, nan where the bin is not in the shipped spectrum."""
    import glob
    a = pd.concat([pd.read_csv(p) for p in glob.glob(f"{DATA}/{v.T}/spectrum/*R100.csv")])
    dep, err = np.full(len(v.w), np.nan), np.full(len(v.w), np.nan)
    for i, (lo, hi) in enumerate(zip(v.wl, v.wh)):
        m = np.abs(a.wave_low - lo) + np.abs(a.wave_hig - hi)
        k = int(np.argmin(m.values))
        if m.values[k] < 2e-3:
            r = a.iloc[k]
            dep[i] = r["rp/rs"] ** 2 * 1e6
            err[i] = r["rp/rs"] * (r["rp/rs_err_low"] + r["rp/rs_err_hih"]) * 1e6
    return dep, err


def dshape(v, t, dep, u, j):
    """d(light curve)/d u_j at fixed depth."""
    e = np.zeros(2)
    e[j] = H
    rp = np.sqrt(dep)
    return (v.shape(t, rp, u - e) - v.shape(t, rp, u + e)) / (2 * H)


class Fit:
    """Every bin's fixed-LD fit, and the linear response of its depth to u1 and u2.

    pd [nb, nt] projects a light curve to depth (ppm) at fixed LD; pu[j] [nb, nt] projects it to the best du_j with depth
    and baseline free; s[:, j] is the depth change (ppm) per unit du_j when du_j is held at a value.
    """

    def __init__(s, v, keep=None, quad=False, ramp=None, ld=None, extra_ld=None):
        s.v = v
        k = v.keep if keep is None else keep
        s.t = t = v.tall[k] - v.toff
        s.x = 2 * (v.w - v.wl[0]) / (v.wh[-1] - v.wl[0]) - 1
        ld = v.ld if ld is None else ld
        nb, nt = len(v.w), len(t)
        s.dep, s.err, s.res = np.zeros(nb), np.zeros(nb), np.zeros((nb, nt))
        s.pd, s.pu, s.eu, s.s = np.zeros((nb, nt)), np.zeros((2, nb, nt)), np.zeros((2, nb)), np.zeros((nb, 2))
        s.du, s.ok, s.r1, s.Z = np.zeros((2, nb)), np.zeros((nb, nt), bool), [], []
        ramp = v.ramp if ramp is None else ramp
        if ramp:  # one ramp rate for the detector, from the white light, as a free rate per bin is not linear
            s.r1w = v.fit1(t, v.fwall[k], v.ldw, True, quad)["r1"]
        for i in range(nb):
            y = v.flall[i][k]
            ok = np.isfinite(y)
            b = v.fit1(t, y, ld[i], ramp, quad)
            s.dep[i], s.err[i], s.res[i] = b["dep"], b["err"], np.nan_to_num(b["res"])
            s.ok[i] = ok
            tt, dd = t[ok], b["dep"] * 1e-6
            X = v.design(tt, dd, ld[i], b["r1"], quad)
            P = np.linalg.pinv(X)
            s.pd[i, ok] = P[0] * 1e6
            Z = [dshape(v, tt, dd, ld[i], j) for j in (0, 1)]
            for j in (0, 1):
                zr = Z[j] - X @ (P @ Z[j])
                s.pu[j, i, ok] = zr / (zr @ zr)
                s.du[j, i] = s.pu[j, i] @ s.res[i]
                s.eu[j, i] = np.sqrt((s.res[i] ** 2).sum() / (ok.sum() - X.shape[1] - 1) / (zr @ zr))
                s.s[i, j] = -s.pd[i, ok] @ Z[j]
            s.r1.append(b["r1"])
        s.block = max(1, round(BLOCK_MIN / (np.median(np.diff(t)) * 1440)))

    def noise(s, n, rng, res=None, shift=False):
        """n draws of the residuals of all bins together: 15 min blocks, or one circular time shift."""
        r = s.filled(rng) if res is None else res
        nt = r.shape[1]
        for _ in range(n):
            if shift:
                yield np.roll(r, rng.integers(s.block, nt - s.block), axis=1)
            else:
                st = rng.integers(0, nt - s.block + 1, int(np.ceil(nt / s.block)))
                yield r[:, (st[:, None] + np.arange(s.block)).ravel()[:nt]]

    def filled(s, rng):
        """Residuals after removing the best du1 of each bin's smooth tilt, masked points filled with white noise."""
        r = s.res.copy()
        rms = np.array([r[i][s.ok[i]].std() for i in range(len(r))])
        g = rng.normal(size=r.shape) * rms[:, None]
        return np.where(s.ok, r, g)

    def ab(s, j, du=None):
        """Weighted straight line du = alpha + beta x; returns (2,) and the [2, nb] weights that make it."""
        W = 1 / s.eu[j] ** 2
        A = np.c_[np.ones_like(s.x), s.x]
        G = np.linalg.solve(A.T @ (A * W[:, None]), A.T * W)
        return G @ (s.du[j] if du is None else du), G


def slope_row(w, e):
    """Row vector: weighted depth slope (ppm/um) from depths (ppm)."""
    W = 1 / e**2
    x = w - (W * w).sum() / W.sum()
    return W * x / (W * x * x).sum()


def grids():
    return pickle.load(open(f"{HERE}/grids.pkl", "rb"))


def delta_u(g, name):
    """u(grid) - u(ours): 1D grids on the same rows against the shipped integration of ours, Stagger against ours."""
    return g["stagger"] - g["ours"] if name == "stagger" else g[name] - g["mps1_tri"]
