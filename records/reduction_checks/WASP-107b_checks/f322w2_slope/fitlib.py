"""Least-squares refits of the WASP-107b F322W2 Stage 4 published-grid light curves (after the GJ 3470b
f322w2_slope fitlib), with the model forms Eureka! 1.4 Stage 5 uses:

flux = batman quadratic transit * (c0 + c1 (t - mean t) [+ c2 (t - mean t)^2]) [* (1 + ypos dy) * (1 + ywidth dsy)]

Times are BMJD_TDB. Clips use Eureka!'s manual_clip slice semantics.
"""

from pathlib import Path
import glob

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
TOP = f"{PAPER}/data/inhouse_reductions/WASP-107b_F322W2"
RAW = f"{PAPER}/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults"
REC = f"{RAW}/NIRCam_F322W2_ECFs"
NINT = 1293
RP0 = 0.1434

# Our production white-light orbit (orbit.json), circular; period from targets.toml
OURS_ORBIT = {
    "t0": 59958.24726309284,
    "per": 5.7214875,
    "a": 18.128750768141927,
    "inc": 89.84857628237864,
    "ecc": 0.0,
    "w": 90.0,
}
# Their Eureka! epf (S5_WASP107b_transit_F322W2_fitpar.epf, orbital block; time_offset 0, so t0 is BMJD_TDB)
THEIR_ORBIT = {"t0": 59958.247242129, "per": 5.72148722, "a": 18.03280, "inc": 89.564, "ecc": 0.054, "w": -1.92}

OUR_CLIP = [(0, 90)]  # start_trim_s 1800 at 20.22 s; the production S5 ecf manual_clip [[0, 90]]
NO_CLIP: list = []  # their S5 ecf has no manual_clip; the paper removes no F322W2 integration


def keep_mask(clips):
    """Boolean mask over the integrations after Eureka!'s manual_clip."""
    k = np.ones(NINT, bool)
    for a, b in clips:
        k[a:b] = False
    return k


def lcfile():
    """Our Stage 4 published-grid light-curve file."""
    return glob.glob(f"{TOP}/nrcalong/Stage4_pub/S4_*/ap9_bg14/*_LCData.h5")[0]


def load(path=None, keep_clipped=False):
    """dict: t (BMJD), flux/err (nch, NINT) with the Stage 4 mask as nan (unless keep_clipped), wave_low/hi,
    ld_quad, y, sy, sky, mask."""
    d = xr.open_dataset(path or lcfile())
    flux, err, mask = d.data.values.copy(), d.err.values.copy(), d.mask.values.copy()
    if not keep_clipped:
        flux[mask] = np.nan
        err[mask] = np.nan
    out = {
        "t": d.time.values.copy(),
        "flux": flux,
        "err": err,
        "mask": mask,
        "wave_low": d.wave_low.values.copy(),
        "wave_hi": d.wave_hi.values.copy(),
        "ld_quad": d["exotic-ld_quad"].values.copy(),
        "y": d.centroid_y.values.copy(),
        "sy": d.centroid_sy.values.copy(),
        "sky": d.skylev.values.copy(),
    }
    d.close()
    return out


def q_to_u(q):
    """Kipping 2013 (q1, q2) -> quadratic (u1, u2), as Eureka!'s kipping2013 law does."""
    s = np.sqrt(q[:, 0])
    return np.column_stack([2 * s * q[:, 1], s * (1 - 2 * q[:, 1])])


def u_to_q(u):
    """Quadratic (u1, u2) -> Kipping (q1, q2)."""
    tot = u[:, 0] + u[:, 1]
    return np.column_stack([tot**2, u[:, 0] / (2 * tot)])


def their_ld_file():
    """The 100 rows of LDCoeffs_ATLAS_F322W2_nl100.txt (their S5 ecf ld_file; the epf sets limb_dark kipping2013)."""
    return np.loadtxt(f"{REC}/LDCoeffs_ATLAS_F322W2_nl100.txt")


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
    """One channel: batman quadratic with fixed u (unless fit_q), c0 + c1 t [+ c2 t^2], optional ypos and ywidth."""

    def __init__(self, lc, ch, u, orbit=OURS_ORBIT, clips=OUR_CLIP, ypos=False, ywidth=False, quad=False, good=None):
        k = keep_mask(clips)
        ok = np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch]) if good is None else good
        good = k & ok
        tk = lc["t"][k]
        self.t = lc["t"][good]
        med = np.nanmedian(lc["flux"][ch][good])
        self.f, self.e = lc["flux"][ch][good] / med, lc["err"][ch][good] / med
        self.tl = self.t - tk.mean()
        self.quad = quad
        self.y = (lc["y"] - lc["y"][k].mean())[good] if ypos else None
        self.sy = (lc["sy"] - lc["sy"][k].mean())[good] if ywidth else None
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.a, self.p.inc = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"]
        self.p.ecc, self.p.w = orbit["ecc"], orbit["w"]
        self.p.rp, self.p.limb_dark, self.p.u = RP0, "quadratic", list(u)
        self.u = np.array(u, float)
        self.m = batman.TransitModel(self.p, self.t)

    def model(self, v):
        self.p.rp = v["rp"]
        if "q1" in v:
            q2 = v.get("q2", u_to_q(self.u[None, :])[0][1])
            self.p.u = list(q_to_u(np.array([[v["q1"], q2]]))[0])
        s = v["c0"] + v["c1"] * self.tl
        if self.quad:
            s = s + v["c2"] * self.tl**2
        if self.y is not None:
            s = s * (1 + v["ypos"] * self.y)
        if self.sy is not None:
            s = s * (1 + v["ywidth"] * self.sy)
        return self.m.light_curve(self.p) * s

    def fit(self, fit_q=False):
        """Least squares; rp error from the Jacobian with chi2/dof = 1 (scatter_mult's role)."""
        names = ["rp", "c0", "c1"]
        x0 = {"rp": RP0, "c0": 1.0, "c1": 0.0, "c2": 0.0, "ypos": 0.0, "ywidth": 0.0}
        lo = {"rp": 0.08, "c0": 0.9, "c1": -1, "c2": -10, "ypos": -10, "ywidth": -10, "q1": 0, "q2": 0}
        hi = {"rp": 0.2, "c0": 1.1, "c1": 1, "c2": 10, "ypos": 10, "ywidth": 10, "q1": 1, "q2": 1}
        if self.quad:
            names.append("c2")
        if self.y is not None:
            names.append("ypos")
        if self.sy is not None:
            names.append("ywidth")
        if fit_q:
            names += ["q1"] if fit_q == "q1" else ["q1", "q2"]
            x0["q1"], x0["q2"] = np.clip(u_to_q(self.u[None, :])[0], 1e-4, 1 - 1e-4)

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
            for i, k in enumerate(names):
                v[f"{k}_err"] = float(np.sqrt(cov[i, i]))
        except np.linalg.LinAlgError:
            v["rp_err"] = np.nan
        v["chi2"], v["n"] = chi2, len(self.f)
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
        "resid": diff / sigma,
        "diff": diff,
    }


def fixed_slope(wave_mid, delta, sigma):
    """Slope (ppm/um) of a per-bin depth change with the pass bar's fixed weights 1/sigma."""
    x = wave_mid - wave_mid.mean()
    return np.polyfit(x, delta, 1, w=1 / sigma)[0]


def reference():
    """The pass-bar reference as depth and depth error in ppm, 100 rows."""
    z = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/WASP-107b/F322W2_Welbanks.csv")
    rp = z["rp/rs"].to_numpy()
    return z, rp**2 * 1e6, 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6


def record_spectrum(name):
    """A spectrum of the record (columns wavelength, bin_width, depth, error) with depth and error in ppm."""
    paths = {
        "eureka": f"{RAW}/FinalSpectra/NIRCam_F322W2_Fiducial_Eureka_Spectrum.txt",
        "pegasus": f"{RAW}/FinalSpectra/Pegasus_NIRCamSpectra/NIRCam_F322W2_Pegasus_Spectrum.txt",
        "tshirt": f"{RAW}/FinalSpectra/tshirt_NIRCamSpectra/NIRCam_F322W2_tshirt_Spectrum.txt",
    }
    a = np.loadtxt(paths[name])
    return a[:, 0], a[:, 1], a[:, 2] * 1e6, a[:, 3] * 1e6


Path(__file__).resolve().parent.joinpath("logs").mkdir(exist_ok=True)
