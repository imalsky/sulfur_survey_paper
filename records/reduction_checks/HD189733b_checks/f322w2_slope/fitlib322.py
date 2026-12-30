"""Least-squares refits of the HD 189733b F322W2 Stage 4 light curves, with the model Eureka! 1.4 Stage 5 uses.

Production model (S5_fit_par.epf, s5_pub): flux = transit(batman, quadratic LD fixed) * (c0 + c1 (t - mean t))
* (1 + r0 exp(-r1 (t - t_first))), r0 in [-0.05, 0.05], r1 in [5, 100] per day; manual_clip [[0, 879], [6500, 7201]]
(30 min start trim; Fu et al. 2024 analysis D spot window), zero-based half-open. Times are BMJD_TDB - 59820.
Options: Zhang et al. 2025 eq. 1 additive form F (1 + A exp(-t/tau) + cy y + cx x + m (t - mean t)); x and y
position terms (linear, or y quadratic as Fu D); a spot template scaled per channel (Fu A); u1 / u2 free.
"""

from pathlib import Path
import glob
import os

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = str(Path(__file__).resolve().parents[4])
TOP = f"{PAPER}/data/inhouse_reductions/HD189733b_F322W2"
REF = f"{PAPER}/records/published_spectra/pass_bar_references/HD189733b"
ZHANG = f"{REF}/F322W2_Zhang.csv"
FU = f"{REF}/F322W2_Fu.csv"
HERE = str(Path(__file__).resolve().parent)
LOGS = f"{HERE}/logs"
TIME_OFFSET = 59820.0
TRIM = 879
SPOT_FU_D = (6500, 7201)  # integrations, zero-based half-open (targets.toml spot_windows)
PER = 2.21857567
ORBIT = {"t0": 0.9377521653805161, "a": 8.924053991284568, "inc": 85.75820124270514}
R1_WHITE = 14.50325308183611
R1_BOUNDS = (5.0, 100.0)
R0_BOUNDS = (-0.05, 0.05)
R1_STARTS = (5.0, 10.0, R1_WHITE, 25.0, 45.0, 70.0, 100.0)
PPM = 1e6


def lcfile(variant="pub", top=TOP):
    """Our Stage 4 light-curve file of one grid."""
    return glob.glob(f"{top}/nrcalong/Stage4_{variant}/S4_*/ap9_bg14/*_LCData.h5")[0]


def load(path=None, trim=TRIM, spot_int=SPOT_FU_D, spot_time=None):
    """Light curves with the start trim and one spot mask (integration range or BMJD-59820 time range) applied.

    Returns dict: t, flux (nch, n) with masked points NaN, err, wave_low, wave_hi, ld_quad, ypos, ysig, xpos (or
    None), flux_white, err_white, idx (integration numbers kept), t_all (every integration).
    """
    d = xr.open_dataset(path or lcfile())
    t_all = d.time.values - TIME_OFFSET
    keep = np.ones(t_all.size, bool)
    keep[:trim] = False
    if spot_int is not None:
        keep[spot_int[0] : spot_int[1]] = False
    if spot_time is not None:
        keep &= ~((t_all >= spot_time[0]) & (t_all <= spot_time[1]))
    flux = d.data.values.copy()
    err = d.err.values.copy()
    m = d.mask.values
    flux[m] = np.nan
    err[m] = np.nan
    out = {
        "t": t_all[keep],
        "flux": flux[:, keep],
        "err": err[:, keep],
        "wave_low": d.wave_low.values,
        "wave_hi": d.wave_hi.values,
        "ld_quad": d["exotic-ld_quad"].values,
        "ypos": d.centroid_y.values[keep],
        "ysig": d.centroid_sy.values[keep],
        "xpos": d.centroid_x.values[keep] if "centroid_x" in d else None,
        "flux_white": d.flux_white.values[keep],
        "err_white": d.err_white.values[keep],
        "idx": np.flatnonzero(keep),
        "t_all": t_all,
    }
    d.close()
    return out


def _norm(a, good):
    """Standardised regressor on the good points."""
    a = a[good]
    return (a - np.mean(a)) / np.std(a)


class Fitter:
    """One channel. Free: rp, c0, c1, ramp (r0, r1), optional u1, u2, cx, cy, cy2, ks (spot), kc (common mode)."""

    def __init__(
        self,
        t,
        flux,
        err,
        u,
        orbit=ORBIT,
        ramp=True,
        additive=False,
        xpos=None,
        ypos=None,
        y2=False,
        spot=None,
        common=None,
    ):
        good = np.isfinite(flux) & np.isfinite(err)
        self.t, self.f, self.e = t[good], flux[good], err[good]
        med = np.median(self.f)
        self.f, self.e = self.f / med, self.e / med
        self.tl_poly = self.t - self.t.mean()
        self.tl_ramp = self.t - self.t[0]
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.rp = orbit["t0"], PER, 0.1557
        self.p.a, self.p.inc, self.p.ecc, self.p.w = orbit["a"], orbit["inc"], 0.0, 90.0
        self.p.limb_dark, self.p.u = "quadratic", list(u)
        self.m = batman.TransitModel(self.p, self.t)
        self.u = list(u)
        self.ramp, self.additive, self.y2 = ramp, additive, y2
        self.x = None if xpos is None else _norm(xpos, good)
        self.y = None if ypos is None else _norm(ypos, good)
        self.spot = None if spot is None else spot[good]
        self.common = None if common is None else common[good]

    def model(self, v):
        """Transit times the systematics model for parameters `v`."""
        self.p.rp = v["rp"]
        self.p.u = [v.get("u1", self.u[0]), v.get("u2", self.u[1])]
        lc = self.m.light_curve(self.p)
        if self.additive:
            s = 1.0 + v["c1"] * self.tl_poly
            if self.ramp:
                s = s + v["r0"] * np.exp(-v["r1"] * self.tl_ramp)
            if self.x is not None:
                s = s + v["cx"] * self.x
            if self.y is not None:
                s = s + v["cy"] * self.y + (v["cy2"] * self.y**2 if self.y2 else 0.0)
            sysm = v["c0"] * s
        else:
            sysm = v["c0"] + v["c1"] * self.tl_poly
            if self.ramp:
                sysm = sysm * (1.0 + v["r0"] * np.exp(-v["r1"] * self.tl_ramp))
            if self.x is not None:
                sysm = sysm * (1.0 + v["cx"] * self.x)
            if self.y is not None:
                sysm = sysm * (1.0 + v["cy"] * self.y + (v["cy2"] * self.y**2 if self.y2 else 0.0))
        if self.spot is not None:
            sysm = sysm * (1.0 + v["ks"] * self.spot)
        if self.common is not None:
            sysm = sysm * (1.0 + v["kc"] * self.common)
        return lc * sysm

    def names(self, fit_u1, fit_u2, fix_r1):
        """Names of the free parameters."""
        n = ["rp", "c0", "c1"]
        n += ["u1"] if fit_u1 else []
        n += ["u2"] if fit_u2 else []
        if self.ramp:
            n += ["r0"] + (["r1"] if fix_r1 is None else [])
        n += ["cx"] if self.x is not None else []
        n += ["cy"] if self.y is not None else []
        n += ["cy2"] if (self.y is not None and self.y2) else []
        n += ["ks"] if self.spot is not None else []
        n += ["kc"] if self.common is not None else []
        return n

    def fit(self, fit_u1=False, fit_u2=False, fix_r1=None, r1_bounds=R1_BOUNDS, r1_starts=R1_STARTS):
        """Least-squares fit from several r1 starts; best values, the scaled and unscaled Rp/R* errors."""
        names = self.names(fit_u1, fit_u2, fix_r1)
        lo = dict(
            rp=0.1,
            c0=0.9,
            c1=-1,
            u1=-1.0,
            u2=-1.0,
            r0=R0_BOUNDS[0],
            r1=r1_bounds[0],
            cx=-1,
            cy=-1,
            cy2=-1,
            ks=-100,
            kc=-100,
        )
        hi = dict(
            rp=0.2, c0=1.1, c1=1, u1=2.0, u2=2.0, r0=R0_BOUNDS[1], r1=r1_bounds[1], cx=1, cy=1, cy2=1, ks=100, kc=100
        )
        best = None
        starts = (
            [fix_r1]
            if (fix_r1 is not None or not self.ramp)
            else [s for s in r1_starts if r1_bounds[0] <= s <= r1_bounds[1]]
        )
        for r1s in starts:
            x0 = dict(
                rp=0.1557,
                c0=1.0,
                c1=0.0,
                u1=self.u[0],
                u2=self.u[1],
                r0=1e-4,
                r1=r1s if r1s is not None else 30.0,
                cx=0.0,
                cy=0.0,
                cy2=0.0,
                ks=0.0,
                kc=0.0,
            )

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
        dof = len(self.f) - len(names)
        try:
            cov = np.linalg.inv(r.jac.T @ r.jac)
            v["rp_err_unscaled"] = float(np.sqrt(cov[0, 0]))
            v["rp_err"] = float(np.sqrt(cov[0, 0] * chi2 / dof))  # errors rescaled to reduced chi2 = 1
        except np.linalg.LinAlgError:
            v["rp_err_unscaled"] = v["rp_err"] = np.nan
        v["chi2"], v["n"], v["redchi"] = chi2, len(self.f), chi2 / dof
        v["resid"] = None
        return v


def fit_all(lc, u=None, workers=None, fitkw=None, **fkw):
    """Fit every channel in parallel (fork). Returns a DataFrame with rp, rp_err, depth, depth errors, r1, ..."""
    from multiprocessing import get_context

    fitkw = fitkw or {}
    n = lc["flux"].shape[0]
    args = [(i, lc, u, fkw, fitkw) for i in range(n)]
    with get_context("fork").Pool(workers or min(n, int(os.environ.get("NWORK", "31")))) as pool:
        rows = pool.map(_one, args)
    df = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    df["depth"] = df.rp**2 * PPM
    df["depth_err"] = 2 * df.rp * df.rp_err * PPM
    df["depth_err_unscaled"] = 2 * df.rp * df.rp_err_unscaled * PPM
    return df


def _one(a):
    i, lc, u, fkw, fitkw = a
    uu = lc["ld_quad"][i] if u is None else u[i]
    kw = dict(fkw)
    for key in ("spot", "common"):
        if key in kw and kw[key] is not None and np.ndim(kw[key]) == 2:
            kw[key] = kw[key][i]
    v = Fitter(lc["t"], lc["flux"][i], lc["err"][i], uu, **kw).fit(**fitkw)
    v.pop("resid")
    v["ch"] = i
    return v


def zhang_on(wave_low):
    """Zhang et al. 2025 rows matched to our bins by the lower edge; depth and error in ppm."""
    z = pd.read_csv(ZHANG)
    idx = [int(np.flatnonzero(np.isclose(z.wave_low, lo, atol=1e-5))[0]) for lo in wave_low]
    z = z.loc[idx].reset_index(drop=True)
    rp = z["rp/rs"].to_numpy()
    return rp**2 * PPM, 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * PPM


def emcee_pub(variant="pub"):
    """Production Stage 5 emcee medians per channel: depth, error (ppm), scatter_mult, r0, r1, c1."""
    rows = []
    for f in glob.glob(f"{TOP}/nrcalong/Stage5_{variant}/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp = t.loc["rp", "50th"]
        rows.append(
            {
                "ch": ch,
                "rp": rp,
                "lo": rp - t.loc["rp", "16th"],
                "hi": t.loc["rp", "84th"] - rp,
                "scatter_mult": t.loc["scatter_mult", "50th"],
                "r0": t.loc["r0", "50th"],
                "r1": t.loc["r1", "50th"],
                "c1": t.loc["c1", "50th"],
            }
        )
    em = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    em["depth"] = em.rp**2 * PPM
    em["depth_err"] = 2 * em.rp * 0.5 * (em.lo + em.hi) * PPM
    return em


def bar(wave_mid, d_ours, e_ours, d_pub, e_pub):
    """compare.py group_bar statistics. Depths in ppm."""
    sigma = np.hypot(e_ours, e_pub)
    w = 1 / sigma**2
    off = np.sum(w * (d_ours - d_pub)) / np.sum(w)
    diff = d_ours - off - d_pub
    x = wave_mid - wave_mid.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1 / sigma, cov="unscaled")
    line = np.polyval(coef, x)
    chi2 = np.sum(((diff - line) / sigma) ** 2) / (len(x) - 2)
    se = np.sqrt(cov[0, 0] * chi2)
    return {
        "offset": off,
        "slope": coef[0],
        "slope_err": np.sqrt(cov[0, 0]),
        "slope_err_scaled": se,
        "n_sigma": abs(coef[0]) / se,
        "chi2dof": chi2,
        "med_abs": np.median(np.abs(diff / sigma)),
        "med_abs_after_line": np.median(np.abs((diff - line) / sigma)),
        "frac2": np.mean(np.abs(diff / sigma) > 2),
        "ratio": np.median(e_ours / e_pub),
    }


def fixed_slope(wave_mid, delta, sigma):
    """Slope (ppm/um) of a per-bin depth change with the pass bar's fixed weights 1/sigma."""
    x = wave_mid - wave_mid.mean()
    return np.polyfit(x, delta, 1, w=1 / sigma)[0]


def line(name, wave, d, d0, e_hold, d_pub, e_pub, extra=""):
    """One log line: change of the slope from the baseline (fixed weights) and the full bar with errors held."""
    sig = np.hypot(e_hold, e_pub)
    s = bar(wave, d, e_hold, d_pub, e_pub)
    return (
        f"{name:44s} dmean {np.mean(d - d0):+7.1f} ppm, dslope {fixed_slope(wave, d - d0, sig):+7.2f}; "
        f"bar slope {s['slope']:+6.1f} +- {s['slope_err_scaled']:4.1f} ({s['n_sigma']:4.2f}; unscaled "
        f"{s['slope_err']:.1f}), median {s['med_abs']:.3f}, after line {s['med_abs_after_line']:.3f}, "
        f"chi2dof {s['chi2dof']:.3f}{extra}"
    )
