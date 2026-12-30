"""Least-squares refits of the WASP-107b SOSS (1201/8) Stage 4 published-grid light curves, after
records/reduction_checks/GJ3470b_checks/f322w2_slope/fitlib.py, with the model forms Eureka! 1.4 Stage 5 uses:

flux = batman quadratic transit * (c0 + c1 (t - mean t))

Times are BMJD_TDB. Clips use Eureka!'s manual_clip slice semantics. Production errors are held: each channel's
rp error is the least-squares one with chi2/dof = 1 (the role of scatter_mult); the pass-bar statistics are
computed with the production (emcee) errors unless stated.
"""

import glob
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
TOP = f"{PAPER}/data/inhouse_reductions/WASP-107b_SOSS"
REF = f"{PAPER}/records/published_spectra/pass_bar_references/WASP-107b"
PER = 5.7214875  # targets.toml
NINT = 678
OUR_CLIP = [(0, 3)]  # production S5 ecf manual_clip
NO_CLIP: list = []
BAND = {"order1": (0.85, 2.81), "order2": (0.63, 0.85)}  # targets.toml fit_band_um (compare.json)


def orbit_ours(det):
    """Our production white-light orbit of the detector (orbit.json), circular."""
    import json

    o = json.load(open(f"{TOP}/orbit.json"))["detectors"][det]
    return {"t0": o["t0_bmjd"], "per": PER, "a": o["a_rs"], "inc": o["inc"], "ecc": 0.0, "w": 90.0}


# Krishnamurthy et al. 2026 Table 1: Tc O1 2460107.50587072, Tc O2 2460107.50585112, b O1 0.1191, b O2 0.1395,
# a = 0.0566 AU and R* = 0.67 Rsun ([38]); a/R* from those two numbers (the paper does not list a/R*).
A_RS_THEIRS = 0.0566 * 1.495978707e11 / (0.67 * 6.957e8)
THEIR_B = {"order1": 0.1191, "order2": 0.1395}
THEIR_T0 = {"order1": 2460107.50587072 - 2400000.5, "order2": 2460107.50585112 - 2400000.5}
# Table 1 quadratic limb darkening of the broadband fits (u1, u2)
THEIR_U = {"order1": (0.2723, 0.2098), "order2": (0.4746, 0.2013)}


def orbit_theirs(det):
    """Their Table 1 orbit of the order (b and Tc per order, a/R* from a and R*)."""
    inc = float(np.degrees(np.arccos(THEIR_B[det] / A_RS_THEIRS)))
    return {"t0": THEIR_T0[det], "per": PER, "a": A_RS_THEIRS, "inc": inc, "ecc": 0.0, "w": 90.0}


def keep_mask(clips):
    k = np.ones(NINT, bool)
    for a, b in clips:
        k[a:b] = False
    return k


def lcfile(det, variant="pub"):
    o = det[-1]
    return glob.glob(f"{TOP}/{det}/Stage4_{variant}/S4_*/ap0_bg0/S4_wasp107b_soss_order{o}_ap0_bg0_LCData.h5")[0]


def load(det, variant="pub"):
    d = xr.open_dataset(lcfile(det, variant))
    flux, err = d.data.values.copy(), d.err.values.copy()
    flux[d.mask.values] = np.nan
    err[d.mask.values] = np.nan
    out = {
        "t": d.time.values.copy(),
        "flux": flux,
        "err": err,
        "wave_low": d.wave_low.values.copy(),
        "wave_hi": d.wave_hi.values.copy(),
        "ld_quad": d["exotic-ld_quad"].values.copy(),
    }
    d.close()
    return out


def production(det, variant="pub"):
    """Our Stage 5 emcee medians per channel: depth and depth error (ppm), scatter_mult, c1."""
    rows = []
    for f in glob.glob(f"{TOP}/{det}/Stage5_{variant}/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp, lo, hi = t.loc["rp", "50th"], t.loc["rp", "16th"], t.loc["rp", "84th"]
        rows.append(
            {
                "ch": ch,
                "rp": rp,
                "d": rp**2 * 1e6,
                "e": 2 * rp * 0.5 * (hi - lo) * 1e6,
                "scatter_mult": t.loc["scatter_mult", "50th"],
                "c1": t.loc["c1", "50th"],
            }
        )
    out = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    edges = np.atleast_2d(np.loadtxt(f"{TOP}/{det}/bins_{variant}.txt"))
    out["wave_low"], out["wave_hig"] = edges[:, 0], edges[:, 1]
    out["wave"] = edges.mean(axis=1)
    return out


def reference(det, lo, hi):
    """Published rows matching our bin edges: depth and depth error in ppm (compare.py's conversion)."""
    z = pd.read_csv(f"{REF}/SOSS_{det}_Krishnamurthy.csv")
    idx = [int(np.flatnonzero((abs(z.wave_low - a) < 1e-5) & (abs(z.wave_hig - b) < 1e-5))[0]) for a, b in zip(lo, hi)]
    z = z.loc[idx].reset_index(drop=True)
    rp = z["rp/rs"].to_numpy()
    return rp**2 * 1e6, 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6


def in_band(det, lo, hi):
    a, b = BAND[det]
    return (lo >= a - 1e-9) & (hi <= b + 1e-9)


def q_to_u(q):
    s = np.sqrt(q[0])
    return np.array([2 * s * q[1], s * (1 - 2 * q[1])])


def u_to_q(u):
    tot = u[0] + u[1]
    return np.array([tot**2, u[0] / (2 * tot)])


class Fitter:
    """One channel: batman quadratic, u fixed unless fit_ld, c0 [+ c1 t]."""

    def __init__(self, lc, ch, u, orbit, clips=OUR_CLIP, slope=True, drop=(), err_floor=None):
        """`drop`: integrations removed. Errors of exactly 0 are dropped, as Eureka! 1.4's masked-array
        likelihood ignores them (S5 likelihood.py ln_like). `err_floor`: errors below this fraction of the
        channel's median error are raised to the median (a repair, not a production setting)."""
        k = keep_mask(clips)
        k[list(drop)] = False
        good = k & np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch]) & (lc["err"][ch] != 0)
        if err_floor is not None:
            e = lc["err"][ch].copy()
            med_e = np.nanmedian(e)
            e[e < err_floor * med_e] = med_e
            lc = dict(lc, err=np.where(np.arange(lc["err"].shape[0])[:, None] == ch, e[None, :], lc["err"]))
        tk = lc["t"][k]
        self.t = lc["t"][good]
        med = np.nanmedian(lc["flux"][ch][good])
        self.f, self.e = lc["flux"][ch][good] / med, lc["err"][ch][good] / med
        self.tl = self.t - tk.mean()
        self.slope = slope
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.a, self.p.inc = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"]
        self.p.ecc, self.p.w = orbit["ecc"], orbit["w"]
        self.p.rp, self.p.limb_dark, self.p.u = 0.144, "quadratic", list(u)
        self.u = np.array(u, float)
        self.m = batman.TransitModel(self.p, self.t)

    def model(self, v):
        self.p.rp = v["rp"]
        if "q1" in v:
            self.p.u = list(q_to_u(np.array([v["q1"], v["q2"]])))
        s = v["c0"] + (v["c1"] * self.tl if self.slope else 0.0)
        return self.m.light_curve(self.p) * s

    def fit(self, fit_ld=False):
        names = ["rp", "c0"] + (["c1"] if self.slope else []) + (["q1", "q2"] if fit_ld else [])
        x0 = {"rp": 0.144, "c0": 1.0, "c1": 0.0}
        lo = {"rp": 0.05, "c0": 0.9, "c1": -1, "q1": 0, "q2": 0}
        hi = {"rp": 0.25, "c0": 1.1, "c1": 1, "q1": 1, "q2": 1}
        if fit_ld:
            x0["q1"], x0["q2"] = np.clip(u_to_q(self.u), 1e-3, 1 - 1e-3)

        def resid(x):
            return (self.f - self.model(dict(zip(names, x)))) / self.e

        r = least_squares(
            resid,
            [x0[k] for k in names],
            bounds=([lo[k] for k in names], [hi[k] for k in names]),
            x_scale="jac",
            xtol=1e-12,
            ftol=1e-12,
            gtol=1e-12,
            max_nfev=20000,
        )
        v = dict(zip(names, r.x))
        chi2 = float(np.sum(r.fun**2))
        try:
            cov = np.linalg.inv(r.jac.T @ r.jac) * chi2 / (len(self.f) - len(names))
            v["rp_err"] = float(np.sqrt(cov[0, 0]))
        except np.linalg.LinAlgError:
            v["rp_err"] = np.nan
        if fit_ld:
            v["u1"], v["u2"] = q_to_u(np.array([v["q1"], v["q2"]]))
        v["chi2"], v["n"] = chi2, len(self.f)
        return v


def bar(wave_mid, d_ours, e_ours, d_pub, e_pub):
    """compare.py group_bar statistics (depths in ppm)."""
    sigma = np.hypot(e_ours, e_pub)
    w = 1 / sigma**2
    off = np.sum(w * (d_ours - d_pub)) / np.sum(w)
    diff = d_ours - off - d_pub
    x = wave_mid - wave_mid.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1 / sigma, cov="unscaled")
    chi2 = np.sum(((diff - np.polyval(coef, x)) / sigma) ** 2) / (len(x) - 2)
    se = np.sqrt(cov[0, 0] * chi2)
    return {
        "offset": off,
        "slope": coef[0],
        "n_sigma": abs(coef[0]) / se,
        "chi2dof": chi2,
        "med_abs": float(np.median(np.abs(diff / sigma))),
        "frac2": float(np.mean(np.abs(diff / sigma) > 2)),
        "ratio": float(np.median(e_ours / e_pub)),
        "resid": diff / sigma,
        "diff": diff,
    }


def fmt(b):
    return (
        f"offset {b['offset']:+7.1f}  med|r| {b['med_abs']:.2f}  >2sig {b['frac2']:.2f}  "
        f"ratio {b['ratio']:.2f}  slope {b['slope']:+8.1f} ({b['n_sigma']:.2f})  chi2/dof(line) {b['chi2dof']:.2f}"
    )


Path(__file__).resolve().parent.joinpath("logs").mkdir(exist_ok=True)
