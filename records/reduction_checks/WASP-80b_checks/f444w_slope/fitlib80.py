"""Least-squares refits of the WASP-80b F444W Stage 4 published-grid light curves (after the HD 189733b
f444w_slope fitlib), with the model forms Eureka! 1.4 Stage 5 uses:

flux = transit (batman quadratic, or fleck with spots, normalised by its first point)
       * (c0 + c1 (t - mean t)) * (1 + ypos (y - mean y)) * (1 + ywidth (sy - mean sy))

Times are absolute BMJD_TDB (Triantafillides et al. use time_offset 0, which matters for fleck's rotation).
Clips use Eureka!'s manual_clip slice semantics.
"""

from pathlib import Path
import glob

import astropy.units as unit
import batman
import fleck
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
TOP = f"{PAPER}/data/inhouse_reductions/WASP-80b_F444W"
REC = (
    f"{PAPER}/records/published_spectra/raw/zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/"
    "final_EurekaResults/final_EurekaResults/F444W_ECFs"
)
NINT = 639

# Our production (orbit.json, S5 epf): period from targets.toml
OURS_ORBIT = {"t0": 60223.568682858546, "per": 3.06785234, "a": 12.59542672725381, "inc": 88.93506867355204}
# Their Eureka! epf (S5_WASP80b_transit_F444W_Arnold_withSpots_fitpar.epf:13-17)
THEIR_EPF_ORBIT = {"t0": 56486.92500202, "per": 3.06785192079346, "a": 12.65, "inc": 88.985}
# Their Table 1 joint fit: P 3.067851917, Tc 2456487.4250142 BJD, log10 a/R* 1.10114, cos i 0.01867
TABLE1_ORBIT = {
    "t0": 2456487.4250142 - 2400000.5,
    "per": 3.067851917,
    "a": 10**1.10114,
    "inc": float(np.degrees(np.arccos(0.01867))),
}

OUR_CLIP = [(0, 54), (321, 331), (357, 451)]
OUR_TRIM_ONLY = [(0, 54)]
THEIR_CLIP = [(None, 75), (-75, None)]

# Their three spots (epf:37-47), contrast prior sigma (epf:35), spotnpts (epf:34)
SPOTS = {
    "rad": np.array([0.10269084159152918, 0.19647802176170395, 0.14540907713407195]),
    "lat": np.array([-12.85916693825341, -18.112023318069422, -18.616240740172525]),
    "lon": np.array([18.9151709012125, 38.60370705178224, 61.767293353348315]),
}
SPOTCON_SIG = 0.01
SPOTNPTS = 400
SPOTROT = 3650000.0  # Eureka! 1.4 AstroModel default when spotrot is not given


def keep_mask(clips):
    """Boolean mask over the 639 integrations after Eureka!'s manual_clip."""
    k = np.ones(NINT, bool)
    for a, b in clips:
        k[a:b] = False
    return k


def lcfile():
    """Our Stage 4 published-grid light-curve file."""
    return glob.glob(f"{TOP}/nrcalong/Stage4_pub/S4_*/ap5_bg15/*_LCData.h5")[0]


def load(path=None):
    """dict: t (BMJD), flux/err (nch, 639) with Stage 4 mask as nan, wave_low/hi, ld_quad, y, sy."""
    d = xr.open_dataset(path or lcfile())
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
        "y": d.centroid_y.values.copy(),
        "sy": d.centroid_sy.values.copy(),
    }
    d.close()
    return out


def their_ld():
    """Their fixed Kipping (q1, q2) per channel (77 rows) and the quadratic u it means in Eureka! 1.4."""
    q = np.loadtxt(f"{REC}/F444W_PolyShiftedOnlyq1_MPS2_Kipping2013_1p5.txt")
    return q, q_to_u(q)


def q_to_u(q):
    """Kipping 2013 (q1, q2) -> quadratic (u1, u2), as AstroModel.py does."""
    s = np.sqrt(q[:, 0])
    return np.column_stack([2 * s * q[:, 1], s * (1 - 2 * q[:, 1])])


def u_to_q(u):
    """Quadratic (u1, u2) -> Kipping (q1, q2)."""
    tot = u[:, 0] + u[:, 1]
    return np.column_stack([tot**2, u[:, 0] / (2 * tot)])


def their_spotcon():
    """Their per-channel spot-contrast prior means (77 rows)."""
    return np.loadtxt(f"{REC}/spotcon_model_F444W_v2.csv")


def production():
    """Our Stage 5 pub emcee medians per channel as depth (ppm) and the bar's depth error."""
    rows = []
    for f in glob.glob(f"{TOP}/nrcalong/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp, lo, hi = t.loc["rp", "50th"], t.loc["rp", "16th"], t.loc["rp", "84th"]
        rows.append({"ch": ch, "rp": rp, "d": rp**2 * 1e6, "e": 2 * rp * 0.5 * (hi - lo) * 1e6})
    out = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    edges = np.loadtxt(f"{TOP}/nrcalong/bins_pub.txt")
    out["wave"] = edges.mean(axis=1)
    return out


class Fitter:
    """One channel. Options: u (quadratic, fixed unless fit_q), orbit, clips, sys terms, spots."""

    def __init__(self, lc, ch, u, orbit=OURS_ORBIT, clips=OUR_CLIP, ypos=False, ywidth=False, spotcon=None):
        k = keep_mask(clips)
        good = k & np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch])
        tk = lc["t"][k]  # Eureka!'s polynomial and centroid means and fleck's grid use every kept integration
        self.t = lc["t"][good]
        med = np.nanmedian(lc["flux"][ch][good])
        self.f, self.e = lc["flux"][ch][good] / med, lc["err"][ch][good] / med
        self.tl = self.t - tk.mean()
        self.y = (lc["y"] - lc["y"][k].mean())[good] if ypos else None
        self.sy = (lc["sy"] - lc["sy"][k].mean())[good] if ywidth else None
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.a, self.p.inc = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"]
        self.p.rp, self.p.ecc, self.p.w, self.p.limb_dark, self.p.u = 0.171, 0.0, 90.0, "quadratic", list(u)
        self.u = np.array(u, float)
        self.spotcon = spotcon
        if spotcon is None:
            self.m = batman.TransitModel(self.p, self.t)
        else:
            self.tf = np.linspace(tk[0], tk[-1], SPOTNPTS)

    def transit(self, v):
        """The astrophysical model for parameters v."""
        self.p.rp = v["rp"]
        if "q1" in v:
            q2 = v.get("q2", u_to_q(self.u[None, :])[0][1])
            self.p.u = list(q_to_u(np.array([[v["q1"], q2]]))[0])
        if self.spotcon is None:
            return self.m.light_curve(self.p)
        star = fleck.Star(spot_contrast=v["spotcon"], u_ld=self.p.u, rotation_period=SPOTROT)
        lc = star.light_curve(
            SPOTS["lon"][:, None] * unit.deg,
            SPOTS["lat"][:, None] * unit.deg,
            SPOTS["rad"][:, None],
            90 * unit.deg,
            planet=self.p,
            times=self.tf,
            fast=True,
        ).flatten()
        # Eureka! FleckModel.py divides by the first point of the curve interpolated to its kept times, which is
        # the fleck grid's first point (the grid starts at the first kept time).
        return np.interp(self.t, self.tf, lc) / lc[0]

    def model(self, v):
        """Transit times systematics."""
        s = v["c0"] + v["c1"] * self.tl
        if self.y is not None:
            s = s * (1 + v["ypos"] * self.y)
        if self.sy is not None:
            s = s * (1 + v["ywidth"] * self.sy)
        return self.transit(v) * s

    def fit(self, fit_q=False):
        """Least squares; rp error from the Jacobian with chi2/dof = 1 (scatter_mult's role)."""
        names = ["rp", "c0", "c1"]
        x0 = {"rp": 0.171, "c0": 1.0, "c1": 0.0, "ypos": 0.0, "ywidth": 0.0}
        lo = {"rp": 0.1, "c0": 0.9, "c1": -1, "ypos": -10, "ywidth": -10, "q1": 0, "q2": 0, "spotcon": 0.5}
        hi = {"rp": 0.25, "c0": 1.1, "c1": 1, "ypos": 10, "ywidth": 10, "q1": 1, "q2": 1, "spotcon": 1.5}
        if self.y is not None:
            names.append("ypos")
        if self.sy is not None:
            names.append("ywidth")
        if fit_q:
            names += ["q1"] if fit_q == "q1" else ["q1", "q2"]
            q0 = u_to_q(self.u[None, :])[0]
            x0["q1"], x0["q2"] = q0
        if self.spotcon is not None:
            names.append("spotcon")
            x0["spotcon"] = self.spotcon

        def resid(x):
            v = dict(zip(names, x))
            r = (self.f - self.model(v)) / self.e
            if self.spotcon is not None:
                r = np.append(r, (v["spotcon"] - self.spotcon) / SPOTCON_SIG)
            return r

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
        chi2 = float(np.sum(r.fun[: len(self.f)] ** 2))
        try:
            cov = np.linalg.inv(r.jac.T @ r.jac) * chi2 / (len(self.f) - len(names))
            v["rp_err"] = float(np.sqrt(cov[0, 0]))
        except np.linalg.LinAlgError:
            v["rp_err"] = np.nan
        v["chi2"], v["n"] = chi2, len(self.f)
        return v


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


def reference():
    """The pass-bar reference (their Eureka! table) as depth and depth error in ppm, 77 rows."""
    z = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/WASP-80b/F444W_Triantafillides.csv")
    rp = z["rp/rs"].to_numpy()
    return z, rp**2 * 1e6, 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6


Path(__file__).resolve().parent.joinpath("logs").mkdir(exist_ok=True)
