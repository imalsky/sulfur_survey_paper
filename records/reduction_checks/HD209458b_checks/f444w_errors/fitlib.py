"""Least-squares refits of the HD 209458b F444W Stage 4 published-grid light curves (after the GJ 3470b
f322w2_slope fitlib), with the model forms Eureka! 1.4 Stage 5 uses:

flux = batman quadratic transit * (c0 + c1 (t - mean t))

Times are BMJD_TDB. Clips use Eureka!'s manual_clip slice semantics (zero-based, half-open).
"""

import glob

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
TOP = f"{PAPER}/data/inhouse_reductions/HD209458b_F444W"
NINT = 7107
# Our production pub-grid orbit (Stage 5 pub epf: orbit.json values), circular
OURS_ORBIT = {
    "t0": 59889.7264630229547038,
    "per": 3.52474859,
    "a": 8.804419071283492,
    "inc": 86.6900809675462,
    "ecc": 0.0,
    "w": 90.0,
}
# Xue et al. 2024 Table 1: t0 visit 1 (Eureka!), a/R* and i from the visit-2 white light, fixed per channel
XUE_ORBIT = {"t0": 59889.72649, "per": 3.52474859, "a": 8.84, "inc": 86.74, "ecc": 0.0, "w": 90.0}
OUR_CLIP = [(0, 440)]  # the production S5 ecf manual_clip
XUE_CLIP = [(0, 990)]  # Xue et al. 2024 Sec. 2: first 990 integrations trimmed


def keep_mask(clips):
    k = np.ones(NINT, bool)
    for a, b in clips:
        k[a:b] = False
    return k


def lcfile():
    return glob.glob(f"{TOP}/nrcalong/Stage4_pub/S4_*/ap5_bg15/*_LCData.h5")[0]


def load():
    """dict: t (BMJD), flux/err (nch, NINT) in electrons with the Stage 4 mask as nan, edges, ld_quad, sky."""
    d = xr.open_dataset(lcfile())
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
        "sky": d.skylev.values.copy(),
    }
    d.close()
    return out


def q_to_u(q1, q2):
    s = np.sqrt(q1)
    return 2 * s * q2, s * (1 - 2 * q2)


def u_to_q(u1, u2):
    tot = u1 + u2
    return tot**2, u1 / (2 * tot)


def production():
    """Our Stage 5 pub emcee medians per channel: rp, depth error (ppm), scatter_mult, as compare.py reads them."""
    rows = []
    for f in glob.glob(f"{TOP}/nrcalong/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp, lo, hi = t.loc["rp", "50th"], t.loc["rp", "16th"], t.loc["rp", "84th"]
        rows.append(
            {"ch": ch, "rp": rp, "e_ppm": 2 * rp * 0.5 * (hi - lo) * 1e6, "scatter_mult": t.loc["scatter_mult", "50th"]}
        )
    return pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)


def reference():
    """The pass-bar reference (pinned Xue Eureka!) as depth and depth error in ppm, in compare.py's conversion."""
    z = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/HD209458b/F444W_Xue_pinned.csv")
    rp = z["rp/rs"].to_numpy()
    return z, rp**2 * 1e6, 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6


class Fitter:
    """One channel: batman quadratic, c0 + c1 t; u fixed, or Kipping q1, q2 free (uniform on [0, 1])."""

    def __init__(self, lc, ch, orbit=OURS_ORBIT, clips=OUR_CLIP):
        k = keep_mask(clips)
        good = k & np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch])
        self.t = lc["t"][good]
        med = np.nanmedian(lc["flux"][ch][good])
        self.f, self.e = lc["flux"][ch][good] / med, lc["err"][ch][good] / med
        self.tl = self.t - lc["t"][k].mean()
        self.u = np.array(lc["ld_quad"][ch], float)
        self.p = batman.TransitParams()
        for key in ("t0", "per", "a", "inc", "ecc", "w"):
            setattr(self.p, key, orbit[key])
        self.p.rp, self.p.limb_dark, self.p.u = 0.12, "quadratic", list(self.u)
        self.m = batman.TransitModel(self.p, self.t)

    def model(self, v):
        self.p.rp = v["rp"]
        if "q1" in v:
            self.p.u = list(q_to_u(v["q1"], v["q2"]))
        return self.m.light_curve(self.p) * (v["c0"] + v["c1"] * self.tl)

    def fit(self, fit_q=False):
        """Least squares; rp error from the Jacobian with chi2/dof = 1 (the role of Eureka!'s scatter_mult)."""
        names = ["rp", "c0", "c1"] + (["q1", "q2"] if fit_q else [])
        q0 = np.clip(u_to_q(*self.u), 1e-3, 1 - 1e-3)
        x0 = {"rp": 0.12, "c0": 1.0, "c1": 0.0, "q1": q0[0], "q2": q0[1]}
        lo = {"rp": 0.05, "c0": 0.9, "c1": -1, "q1": 0, "q2": 0}
        hi = {"rp": 0.2, "c0": 1.1, "c1": 1, "q1": 1, "q2": 1}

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
        dof = len(self.f) - len(names)
        cov = np.linalg.inv(r.jac.T @ r.jac) * chi2 / dof
        v["rp_err"] = float(np.sqrt(cov[0, 0]))
        v["scatter_mult"] = float(np.sqrt(chi2 / dof))
        v["n"] = len(self.f)
        v["resid"] = self.f - self.model(v)
        return v
