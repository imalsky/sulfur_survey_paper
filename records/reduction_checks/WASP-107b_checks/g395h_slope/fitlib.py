"""Least-squares refits of the WASP-107b G395H Stage 4 published-grid light curves (pattern of
records/reduction_checks/HAT-P-1b_checks/nrs2_slope/fitlib.py), with the model of Eureka! 1.4 Stage 5 production:

flux = batman quadratic transit * (c0 + c1 (t - mean t) [+ c2 (t - mean t)^2] [+ cy dy + cs dsy]) [+ k spot(t)]

Production removes integrations 803-839 (manual_clip [[803, 840]], end exclusive in eureka/lib/util.py) and the
Stage 4 sigma-clip mask. Times are BMJD_TDB. Each detector has its own white-light orbit (orbit.json).
"""

import glob
import json
from multiprocessing import Pool
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
TOP = f"{PAPER}/data/inhouse_reductions/WASP-107b_G395H"
HERE = Path(__file__).resolve().parent
LOGS = HERE / "logs"
SCRATCH = Path(f"{PAPER}/scratch/par/w107_g395h_slope")
PER = 5.7214875  # days, targets.toml [WASP-107b_G395H]
CLIP_PROD = (803, 840)  # production manual_clip, python slice
NPROC = 18  # CPUs 50-67
GRIDS = f"{PAPER}/data/reduction_reference_files/exotic_ld_data"
MODE = "JWST_NIRSpec_G395H"
# Sing et al. 2024 Methods (FIREFLy): offsets added to the Stagger model q1, q2 before the fixed-LD refit
Q_OFFSET_SING = (-0.0378, 0.175)

_o = json.load(open(f"{TOP}/orbit.json"))["detectors"]
OURS = {d: {"t0": _o[d]["t0_bmjd"], "a": _o[d]["a_rs"], "inc": _o[d]["inc"]} for d in ("nrs1", "nrs2")}
# Catalogue orbit of targets.toml (t0 carried to this epoch)
_t0c = 2457584.329899 - 2400000.5
CATALOGUE = {"t0": _t0c + round((60118.4489 - _t0c) / PER) * PER, "a": 18.164, "inc": 89.57}


def lcfile(det):
    """Our Stage 4 published-grid light-curve file (one run folder per detector)."""
    f = glob.glob(f"{TOP}/{det}/Stage4_pub/S4_*/ap4_bg8/*_LCData.h5")
    if len(f) != 1:
        raise RuntimeError(f"{det}: {len(f)} Stage 4 pub files")
    return f[0]


def load(det):
    """dict: t (BMJD), flux/err (nch, nint) with the Stage 4 mask as nan, edges, LD, position, width, sky."""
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
        "y": d.centroid_y.values.copy(),
        "sy": d.centroid_sy.values.copy(),
        "sky": d.skylev.values.copy(),
        "white": np.where(d.mask_white.values, np.nan, d.flux_white.values),
        "white_err": d.err_white.values.copy(),
        "ld_white": d["exotic-ld_quad_white"].values[0].copy(),
    }
    d.close()
    return out


def production(det):
    """Our Stage 5 pub emcee medians per channel: rp, depth and the bar's error (ppm), lsq rp, scatter_mult."""
    rows = []
    for f in glob.glob(f"{TOP}/{det}/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        q = pd.read_csv(f.replace("emcee_fitparams", "emcee_lsq_fitparams")).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp = t.loc["rp", "50th"]
        rows.append(
            {
                "ch": ch,
                "rp": rp,
                "d": rp**2 * 1e6,
                "e": 2 * rp * 0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"]) * 1e6,
                "rp_lsq": q.loc["rp", "Mean"],
                "scatter_mult": t.loc["scatter_mult", "50th"],
            }
        )
    out = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    edges = np.loadtxt(f"{TOP}/{det}/bins_pub.txt")
    if len(out) != len(edges):
        raise RuntimeError(f"{det}: {len(out)} fits for {len(edges)} bins")
    out["wave_low"], out["wave_hi"] = edges[:, 0], edges[:, 1]
    out["wave"] = edges.mean(axis=1)
    return out


def reference(det, prod):
    """The pass-bar reference (Sing et al. 2024 archive table) on our bins: depth, error (ppm), as compare.py."""
    z = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/WASP-107b/G395H_{det.upper()}_Sing.csv")
    idx = []
    for lo, hi in zip(prod.wave_low, prod.wave_hi):
        m = np.flatnonzero((np.abs(z.wave_low - lo) < 1e-5) & (np.abs(z.wave_hig - hi) < 1e-5))
        if len(m) != 1:
            raise RuntimeError(f"{det}: bin {lo}-{hi} matches {len(m)}")
        idx.append(m[0])
    z = z.loc[idx].reset_index(drop=True)
    rp = z["rp/rs"].to_numpy()
    return rp**2 * 1e6, 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6


def bar(wave, d_ours, e_ours, d_pub, e_pub):
    """compare.py group_bar statistics (depths in ppm)."""
    sigma = np.hypot(e_ours, e_pub)
    w = 1 / sigma**2
    off = np.sum(w * (d_ours - d_pub)) / np.sum(w)
    diff = d_ours - off - d_pub
    x = wave - wave.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1 / sigma, cov="unscaled")
    chi2 = np.sum(((diff - np.polyval(coef, x)) / sigma) ** 2) / (len(x) - 2)
    se = np.sqrt(cov[0, 0] * chi2)
    return {
        "offset": off,
        "slope": coef[0],
        "slope_err": np.sqrt(cov[0, 0]),
        "slope_err_scaled": se,
        "n_sigma": abs(coef[0]) / se,
        "n_sigma_unscaled": abs(coef[0]) / np.sqrt(cov[0, 0]),
        "med_abs": np.median(np.abs(diff / sigma)),
        "frac2": np.mean(np.abs(diff / sigma) > 2),
        "ratio": np.median(e_ours / e_pub),
        "diff": diff,
    }


def u_to_q(u):
    """Kipping (2013) q1, q2 from quadratic u1, u2."""
    tot = u[..., 0] + u[..., 1]
    return np.stack([tot**2, u[..., 0] / (2 * tot)], axis=-1)


def q_to_u(q):
    """Quadratic u1, u2 from Kipping (2013) q1, q2."""
    s = np.sqrt(q[..., 0])
    return np.stack([2 * s * q[..., 1], s * (1 - 2 * q[..., 1])], axis=-1)


def keep_mask(n, clips=(CLIP_PROD,), trim_start=0):
    """Boolean over integrations: False inside each (start, end) slice and before trim_start."""
    k = np.ones(n, bool)
    for a, b in clips:
        k[a:b] = False
    k[:trim_start] = False
    return k


class Fitter:
    """One channel. Free: rp, c0, c1 [, c2] [, cy, cs] [, spot scale] [, q1, q2 in 0-1]."""

    def __init__(self, lc, ch, u, orbit, keep, quad=False, pos=False, spot=None):
        good = np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch]) & keep
        self.t = lc["t"][good]
        med = np.nanmedian(lc["flux"][ch][good])
        self.f, self.e = lc["flux"][ch][good] / med, lc["err"][ch][good] / med
        self.tl = self.t - self.t.mean()
        self.dy = lc["y"][good] - lc["y"][good].mean()
        self.ds = lc["sy"][good] - lc["sy"][good].mean()
        self.spot = None if spot is None else spot[good]
        self.quad, self.pos = quad, pos
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.a, self.p.inc = orbit["t0"], PER, orbit["a"], orbit["inc"]
        self.p.ecc, self.p.w, self.p.rp, self.p.limb_dark, self.p.u = 0.0, 90.0, 0.144, "quadratic", list(u)
        self.u = np.array(u, float)
        self.m = batman.TransitModel(self.p, self.t)

    def names(self, free_q):
        """Free parameter names."""
        n = ["rp", "c0", "c1"] + ["c2"] * self.quad + ["cy", "cs"] * self.pos + ["k"] * (self.spot is not None)
        return n + ["q1", "q2"] * free_q

    def model(self, v):
        """Model flux for parameter dict v."""
        self.p.rp = v["rp"]
        self.p.u = list(q_to_u(np.array([v["q1"], v["q2"]]))) if "q1" in v else list(self.u)
        s = v["c0"] + v["c1"] * self.tl + v.get("c2", 0.0) * self.tl**2
        s = s + v.get("cy", 0.0) * self.dy + v.get("cs", 0.0) * self.ds
        out = self.m.light_curve(self.p) * s
        return out + v["k"] * self.spot if "k" in v else out

    def fit(self, free_q=False):
        """Least squares; rp error from the Jacobian scaled to chi2/dof = 1."""
        names = self.names(free_q)
        q0 = np.clip(u_to_q(self.u), 0.01, 0.99)
        x0 = {"rp": 0.144, "c0": 1.0, "c1": 0.0, "c2": 0.0, "cy": 0.0, "cs": 0.0, "k": 0.0, "q1": q0[0], "q2": q0[1]}
        lo = {"rp": 0.05, "c0": 0.9, "c1": -1, "c2": -10, "cy": -10, "cs": -10, "k": -100, "q1": 0, "q2": 0}
        hi = {"rp": 0.25, "c0": 1.1, "c1": 1, "c2": 10, "cy": 10, "cs": 10, "k": 100, "q1": 1, "q2": 1}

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
        v["chi2"], v["n"], v["k_par"] = chi2, len(self.f), len(names)
        return v


_JOB = {}


def _one(ch):
    j = _JOB
    v = Fitter(j["lc"], ch, j["u"][ch], j["orbit"], j["keep"], j["quad"], j["pos"], j["spot"]).fit(j["free_q"])
    return {"ch": ch, **v}


def run_case(det, u, orbit, keep, quad=False, pos=False, spot=None, free_q=False, lc=None):
    """Fit every channel of one detector in NPROC processes; DataFrame with ch, rp, d (ppm) and the fit."""
    _JOB.update(
        lc=load(det) if lc is None else lc,
        u=np.asarray(u, float),
        orbit=orbit,
        keep=keep,
        quad=quad,
        pos=pos,
        spot=spot,
        free_q=free_q,
    )
    with Pool(NPROC) as pool:
        rows = pool.map(_one, range(len(_JOB["u"])))
    out = pd.DataFrame(rows)
    out["d"] = out.rp**2 * 1e6
    return out


def stagger_u(lc, mu_min=0.1, grid=("stagger", 0.0, 4500, 4.5, "nearest"), bands=None):
    """Quadratic u from plain ExoTiC-LD 3.2.1 per bin (or per (low, high) um band in `bands`).

    Default grid: Stagger at the node on disk (4500 K, log g 4.5, [M/H] 0); `grid` is (model, M_H, Teff, logg,
    interpolation). The G395H throughput file starts at 2.87 um; it is extended blueward by Eureka! 1.4's polynomial
    (generate_LD.py, the G395H branch, which production always takes), so the bins below 2.87 um have coefficients.
    """
    from exotic_ld import StellarLimbDarkening  # noqa: PLC0415

    model, mh, teff, logg, interp = grid
    sld = StellarLimbDarkening(
        M_H=mh,
        Teff=teff,
        logg=logg,
        ld_model=model,
        ld_data_path=GRIDS,
        interpolate_type=interp,
        ld_data_version="",
        verbose=0,
    )
    tw, tp = sld._read_sensitivity_data(MODE)
    use = (tw > 32000) | (tw < 30000)
    poly = np.polyfit(tw[use], tp[use], deg=7)
    wpoly = np.linspace(2.733e4, tw[0], 10000)
    tpoly = np.clip(np.polyval(poly, wpoly) - 0.015, 0, None)
    cw, ct = np.append(wpoly, tw), np.append(tpoly, tp)
    bands = zip(lc["wave_low"], lc["wave_hi"]) if bands is None else bands
    return np.array(
        [sld.compute_quadratic_ld_coeffs([a * 1e4, b * 1e4], "custom", cw, ct, mu_min=mu_min) for a, b in bands]
    )


SPOT_SMOOTH_INT = 10  # Gaussian sigma in integrations (19 s each), the 190 s of the survey's spot-window rule
WIDE = [(787, 870), (942, 980)]  # NRS1 runs of their record (784-866, 939-976) in our integration numbers (+3)
SPOT_REGION = (787, 870)  # where the spot template is non-zero
TRIM = 3  # their white-light record starts at our integration 3


def their_orbit():
    """The orbit fitted to their white-light record by s1 (both detectors, production window) [E]."""
    orb = pd.read_csv(LOGS / "their_orbit.csv")
    r = orb[(orb["mask"] == "production window") & (orb.dets == "nrs1+nrs2")].iloc[0]
    return {"t0": r.t0, "a": r.a, "inc": r.inc}


def spot_template(lc, orbit):
    """Smoothed white-light residual inside SPOT_REGION (zero elsewhere), fitted out of WIDE; flux units."""
    from scipy.ndimage import gaussian_filter1d  # noqa: PLC0415

    t, f, e = lc["t"], lc["white"], lc["white_err"]
    keep = keep_mask(len(t), WIDE) & np.isfinite(f)
    tl = t - t[keep].mean()
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w = orbit["t0"], PER, orbit["a"], orbit["inc"], 0.0, 90.0
    p.rp, p.limb_dark, p.u = 0.144, "quadratic", list(lc["ld_white"])
    m = batman.TransitModel(p, t)

    def model(x):
        p.rp = x[0]
        return m.light_curve(p) * (x[1] + x[2] * tl)

    med = np.nanmedian(f[keep])
    x = least_squares(lambda x: ((f / med - model(x)) / (e / med))[keep], [0.144, 1, 0]).x
    res = np.nan_to_num(f / med - model(x))
    sm = gaussian_filter1d(res, SPOT_SMOOTH_INT)
    out = np.zeros_like(sm)
    out[SPOT_REGION[0] : SPOT_REGION[1]] = sm[SPOT_REGION[0] : SPOT_REGION[1]]
    return out


LOGS.mkdir(exist_ok=True)
