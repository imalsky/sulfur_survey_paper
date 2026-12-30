"""Least-squares refits of the HAT-P-1b G395H NRS2 Stage 4 published-grid light curves (adapted from
records/reduction_checks/GJ3470b_checks/f444w_slope/fitlib.py), with the model forms Eureka! 1.4 Stage 5 uses:

flux = batman quadratic transit * (c0 + c1 (t - mean t) [+ c2 (t - mean t)^2])

Times are BMJD_TDB (Stage 4 time axis). No integrations are clipped in production (manual_clip None).
"""

from pathlib import Path
import glob
import json

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
TOP = f"{PAPER}/data/inhouse_reductions/HAT-P-1b"
HERE = Path(__file__).resolve().parent
PER_OURS = 4.46529976  # targets.toml (pscomppars)

_o = json.load(open(f"{TOP}/orbit.json"))["detectors"]
# Our production white-light orbits (orbit.json), circular, each detector alone
OURS_NRS2 = {
    "t0": _o["nrs2"]["t0_bmjd"],
    "per": PER_OURS,
    "a": _o["nrs2"]["a_rs"],
    "inc": _o["nrs2"]["inc"],
    "ecc": 0.0,
    "w": 90.0,
}
OURS_NRS1 = {
    "t0": _o["nrs1"]["t0_bmjd"],
    "per": PER_OURS,
    "a": _o["nrs1"]["a_rs"],
    "inc": _o["nrs1"]["inc"],
    "ecc": 0.0,
    "w": 90.0,
}
# Ashtari et al. 2026 Table A1, Eureka! column (joint NRS1+NRS2 white-light fit): P 4.4652934 (fixed, Ment et al.
# 2018), T0 2460633.22878 BJD_TDB, a/R* 9.975, i 85.728 deg; circular (no e is stated)
TABLE_A1 = {"t0": 2460633.22878 - 2400000.5, "per": 4.4652934, "a": 9.975, "inc": 85.728, "ecc": 0.0, "w": 90.0}


def lcfile(det="nrs2"):
    """Our Stage 4 published-grid light-curve file."""
    return glob.glob(f"{TOP}/{det}/Stage4_pub/S4_*/ap4_bg8/*_LCData.h5")[0]


def load(det="nrs2"):
    """dict: t (BMJD), flux/err (nch, nint) with the Stage 4 mask as nan, wave_low/hi, ld_quad, ld_quad_white."""
    d = xr.open_dataset(lcfile(det))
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
        "ld_quad_white": d["exotic-ld_quad_white"].values.copy(),
    }
    d.close()
    return out


def production(det="nrs2"):
    """Our Stage 5 pub emcee medians per channel: rp, depth (ppm), the bar's depth error, scatter_mult."""
    rows = []
    for f in glob.glob(f"{TOP}/{det}/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp, lo, hi = t.loc["rp", "50th"], t.loc["rp", "16th"], t.loc["rp", "84th"]
        rows.append(
            {
                "ch": ch,
                "rp": rp,
                "d": rp**2 * 1e6,
                "e": 2 * rp * 0.5 * (hi - lo) * 1e6,
                "c0": t.loc["c0", "50th"],
                "c1": t.loc["c1", "50th"],
                "scatter_mult": t.loc["scatter_mult", "50th"],
            }
        )
    out = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    edges = np.loadtxt(f"{TOP}/{det}/bins_pub.txt")
    out["wave"] = edges.mean(axis=1)
    return out


def reference(det="NRS2", column="EurTD"):
    """Published depth and depth error (ppm) on our bins. EurTD from the pass-bar file; FireTD/TswTD from the
    journal table (unpacked copy in aj_unpacked/, read as text).
    """
    if column == "EurTD":
        z = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/HAT-P-1b/G395H_{det}_Ashtari.csv")
        rp = z["rp/rs"].to_numpy()
        return (
            z["wave"].to_numpy(),
            rp**2 * 1e6,
            2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6,
        )
    rows = []
    for line in open(HERE / "aj_unpacked" / "dbf2.txt"):
        parts = line.split()
        if len(parts) == 9 and parts[0][0].isdigit() and "." in parts[0]:
            rows.append([float(p) for p in parts])
    a = np.array(rows)
    sel = a[:, 0] > 3.77 if det == "NRS2" else a[:, 0] < 3.77
    a = a[sel]
    col = {"EurTD_raw": (2, None), "FireTD": (5, 6), "TswTD": (7, 8)}[column]
    if col[1] is None:
        return a[:, 0], a[:, 2], 0.5 * (a[:, 3] + a[:, 4])
    return a[:, 0], a[:, col[0]], a[:, col[1]]


def u_to_q(u):
    tot = u[..., 0] + u[..., 1]
    return np.stack([tot**2, u[..., 0] / (2 * tot)], axis=-1)


class Fitter:
    """One channel: batman quadratic with fixed u (or free u in 0-1), c0 + c1 t [+ c2 t^2]."""

    def __init__(self, lc, ch, u, orbit=OURS_NRS2, quad=False, clip=None):
        good = np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch])
        if clip is not None:
            good &= clip
        self.t = lc["t"][good]
        med = np.nanmedian(lc["flux"][ch][good])
        self.f, self.e = lc["flux"][ch][good] / med, lc["err"][ch][good] / med
        self.tl = self.t - self.t.mean()
        self.quad = quad
        self.p = batman.TransitParams()
        for k in ("t0", "per", "inc", "ecc", "w"):
            setattr(self.p, k, orbit[k])
        self.p.a = orbit["a"]
        self.p.rp, self.p.limb_dark, self.p.u = 0.118, "quadratic", list(u)
        self.u = np.array(u, float)
        self.m = batman.TransitModel(self.p, self.t)

    def model(self, v):
        self.p.rp = v["rp"]
        self.p.u = [v.get("u1", self.u[0]), v.get("u2", self.u[1])]
        s = v["c0"] + v["c1"] * self.tl + (v["c2"] * self.tl**2 if self.quad else 0.0)
        return self.m.light_curve(self.p) * s

    def names(self, free_u=False):
        n = ["rp", "c0", "c1"] + (["c2"] if self.quad else [])
        return n + (["u1", "u2"] if free_u else [])

    def fit(self, free_u=False, u0=None):
        """Least squares; rp error from the Jacobian with chi2/dof = 1 (scatter_mult's role)."""
        names = self.names(free_u)
        x0 = {"rp": 0.118, "c0": 1.0, "c1": 0.0, "c2": 0.0}
        lo = {"rp": 0.05, "c0": 0.9, "c1": -1, "c2": -10, "u1": 0.0, "u2": 0.0}
        hi = {"rp": 0.2, "c0": 1.1, "c1": 1, "c2": 10, "u1": 1.0, "u2": 1.0}
        if free_u:
            start = self.u if u0 is None else np.asarray(u0, float)
            x0["u1"], x0["u2"] = np.clip(start, 1e-4, 1 - 1e-4)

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
        v["chi2"], v["n"], v["k"] = chi2, len(self.f), len(names)
        return v


def bar_slope(wave_mid, d_ours, e_ours, d_pub, e_pub):
    """compare.py group_bar statistics. Depths in ppm."""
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
        "frac2": np.mean(np.abs(diff / sigma) > 2),
        "ratio": np.median(e_ours / e_pub),
        "diff": diff,
    }


HERE.joinpath("logs").mkdir(exist_ok=True)
