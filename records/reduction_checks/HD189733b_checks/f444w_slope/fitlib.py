"""Least-squares refits of the HD 189733b F444W Stage 4 light curves, with the model Eureka! 1.4 Stage 5 uses.

flux = transit(batman, quadratic LD) * (c0 + c1 (t - mean t)) * (1 + r0 exp(-r1 (t - t_first)))
optionally times (1 + cx dx + cy dy) for position terms (Zhang et al. 2025 eq. 1 uses x, y linear).
Times are BMJD_TDB - 59816 after the [0, 660] manual clip, as in the Stage 5 control file.
"""

from pathlib import Path
import glob

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = str(Path(__file__).resolve().parents[4])
TOP = f"{PAPER}/data/inhouse_reductions/HD189733b_F444W"
ZHANG = f"{PAPER}/records/published_spectra/pass_bar_references/HD189733b/F444W_Zhang.csv"
TIME_OFFSET = 59816.0
CLIP = 660
PER = 2.21857567
ORBIT = {"t0": 0.5005371112856665, "a": 8.89726281449208, "inc": 85.72814360566859}
R1_BOUNDS = (5.0, 100.0)
R0_BOUNDS = (-0.05, 0.05)
R1_STARTS = (5.0, 10.0, 20.0, 45.567766660518586, 70.0, 100.0)


def lcfile(variant="pub"):
    """Our Stage 4 light-curve file of one grid."""
    return glob.glob(f"{TOP}/nrcalong/Stage4_{variant}/S4_*/ap5_bg15/*_LCData.h5")[0]


def load(path=None):
    """Return dict: t (n,), flux (nch, n) masked to nan, err, wave_low, wave_hi, ld_quad (nch, 2), ypos, ysig."""
    d = xr.open_dataset(path or lcfile())
    t = d.time.values - TIME_OFFSET
    flux = d.data.values.copy()
    err = d.err.values.copy()
    m = d.mask.values
    flux[m] = np.nan
    err[m] = np.nan
    sl = slice(CLIP, None)
    out = {
        "t": t[sl],
        "flux": flux[:, sl],
        "err": err[:, sl],
        "wave_low": d.wave_low.values,
        "wave_hi": d.wave_hi.values,
        "ld_quad": d["exotic-ld_quad"].values,
        "ypos": d.centroid_y.values[sl],
        "ysig": d.centroid_sy.values[sl],
    }
    d.close()
    return out


class Fitter:
    """One channel. free: subset of rp, u1, u2, c0, c1, r0, r1, cx, cy; fixed values in `fixed`."""

    def __init__(self, t, flux, err, u, orbit=ORBIT, ramp=True, xpos=None, ypos=None):
        good = np.isfinite(flux) & np.isfinite(err)
        self.t, self.f, self.e = t[good], flux[good], err[good]
        med = np.median(self.f)
        self.f, self.e = self.f / med, self.e / med
        self.tl_poly = self.t - self.t.mean()
        self.tl_ramp = self.t - self.t[0]
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.rp = orbit["t0"], PER, 0.155
        self.p.a, self.p.inc, self.p.ecc, self.p.w = orbit["a"], orbit["inc"], 0.0, 90.0
        self.p.limb_dark, self.p.u = "quadratic", list(u)
        self.m = batman.TransitModel(self.p, self.t)
        self.u = list(u)
        self.ramp = ramp
        self.x = None if xpos is None else (xpos[good] - np.mean(xpos[good])) / np.std(xpos[good])
        self.y = None if ypos is None else (ypos[good] - np.mean(ypos[good])) / np.std(ypos[good])

    def model(self, v):
        """Transit times the systematics model for parameters `v`."""
        self.p.rp = v["rp"]
        self.p.u = [v.get("u1", self.u[0]), v.get("u2", self.u[1])]
        lc = self.m.light_curve(self.p)
        sysm = v["c0"] + v["c1"] * self.tl_poly
        if self.ramp:
            sysm = sysm * (1.0 + v["r0"] * np.exp(-v["r1"] * self.tl_ramp))
        if self.x is not None:
            sysm = sysm * (1.0 + v["cx"] * self.x)
        if self.y is not None:
            sysm = sysm * (1.0 + v["cy"] * self.y)
        return lc * sysm

    def names(self, fit_u2=False, fit_u1=False, fix_r1=None):
        """Names of the free parameters."""
        n = ["rp", "c0", "c1"]
        if fit_u1:
            n.append("u1")
        if fit_u2:
            n.append("u2")
        if self.ramp:
            n.append("r0")
            if fix_r1 is None:
                n.append("r1")
        if self.x is not None:
            n.append("cx")
        if self.y is not None:
            n.append("cy")
        return n

    def fit(self, fit_u2=False, fit_u1=False, fix_r1=None, r1_starts=R1_STARTS, u2_bounds=(-1.0, 1.0)):
        """Least-squares fit from several r1 starts; best values and the Rp/R* error."""
        names = self.names(fit_u2, fit_u1, fix_r1)
        lo = {
            "rp": 0.1,
            "c0": 0.9,
            "c1": -1,
            "u1": -1.0,
            "u2": u2_bounds[0],
            "r0": R0_BOUNDS[0],
            "r1": R1_BOUNDS[0],
            "cx": -1,
            "cy": -1,
        }
        hi = {
            "rp": 0.2,
            "c0": 1.1,
            "c1": 1,
            "u1": 2.0,
            "u2": u2_bounds[1],
            "r0": R0_BOUNDS[1],
            "r1": R1_BOUNDS[1],
            "cx": 1,
            "cy": 1,
        }
        best = None
        starts = [fix_r1] if (fix_r1 is not None or not self.ramp) else r1_starts
        for r1s in starts:
            x0 = {
                "rp": 0.1556,
                "c0": 1.0,
                "c1": 0.0,
                "u1": self.u[0],
                "u2": self.u[1],
                "r0": 1e-4,
                "r1": r1s if r1s is not None else 30.0,
                "cx": 0.0,
                "cy": 0.0,
            }

            def resid(x):
                v = dict(zip(names, x))
                if self.ramp and fix_r1 is not None:
                    v["r1"] = fix_r1
                return (self.f - self.model(v)) / self.e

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
            chi2 = float(np.sum(r.fun**2))
            if best is None or chi2 < best[0]:
                best = (chi2, r)
        chi2, r = best
        v = dict(zip(names, r.x))
        if self.ramp and fix_r1 is not None:
            v["r1"] = fix_r1
        # covariance with errors rescaled to reduced chi2 = 1 (the role of scatter_mult)
        J = r.jac
        try:
            cov = np.linalg.inv(J.T @ J) * chi2 / (len(self.f) - len(names))
            v["rp_err"] = float(np.sqrt(cov[0, 0]))
        except np.linalg.LinAlgError:
            v["rp_err"] = np.nan
        v["chi2"] = chi2
        v["n"] = len(self.f)
        return v


def zhang():
    """The Zhang et al. 2025 pass-bar reference table."""
    z = pd.read_csv(ZHANG)
    return z


def bar_slope(wave_mid, d_ours, e_ours, d_pub, e_pub):
    """compare.py group_bar slope statistic. Depths in ppm."""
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
        "slope_err": np.sqrt(cov[0, 0]),
        "slope_err_scaled": se,
        "n_sigma": abs(coef[0]) / se,
        "chi2dof": chi2,
        "med_abs": np.median(np.abs(diff / sigma)),
    }


def fixed_slope(wave_mid, delta, sigma):
    """Slope (ppm/um) of a per-bin depth change with the pass bar's fixed weights 1/sigma."""
    x = wave_mid - wave_mid.mean()
    return np.polyfit(x, delta, 1, w=1 / sigma)[0]
