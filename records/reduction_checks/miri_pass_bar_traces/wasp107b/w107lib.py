"""WASP-107b MIRI LRS pass-bar trace: shared data, model and bar statistics.

Reads our Stage 4 `pub` light curves (34 channels on the Dyrek et al. 2024 grid carried to the pinned map), the
production Stage 5 emcee results and the pinned Dyrek reference. The light-curve model copies Eureka! 1.4 Stage 5
as production ran it (ecf/mirimage/s5_pub): batman transit x polynomial in (t - mean kept t) x
(1 + r0 exp(-r1 (t - first t after the clip))), per-point errors from Stage 4, the Stage 4 mask, manual_clip
[[0, 250]]. Fits are weighted least squares (scipy, bounded); the depth error is the Jacobian's scaled by
sqrt(chi2/dof), the least-squares form of a fitted error multiplier.

bar() is code/reduction_pipeline/compare.py group_bar on arrays.
"""

from pathlib import Path

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
VISIT = PAPER / "data/inhouse_reductions/WASP-107b_MIRI_LRS"
LCFILE = VISIT / (
    "mirimage/Stage4_pub/S4_2026-12-18_wasp107b_miri_lrs_mirimage_run1/ap5_bg11/"
    "S4_wasp107b_miri_lrs_mirimage_ap5_bg11_LCData.h5"
)
SPECFILE = LCFILE.with_name("S4_wasp107b_miri_lrs_mirimage_ap5_bg11_SpecData.h5")
PINNED = PAPER / "records/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv"
WELB = PAPER / ("records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults")
HERE = Path(__file__).resolve().parent
CLIP = 250  # manual_clip [[0, 250]]

# Orbits (BMJD_TDB). Ours: orbit.json; Dyrek et al. 2024 Suppl. Inf. Table 1, Eureka! column (period fixed, ref. 2);
# Welbanks et al. 2024 record S5_wasp107b_transit_lrs_fitpar.epf (t0 moved forward one period).
OURS = {
    "t0": 59963.96876355709,
    "per": 5.7214875,
    "a": 18.02036143698463,
    "inc": 89.54602535912915,
    "ecc": 0.0,
    "w": 90.0,
}
DYREK = {"t0": 59963.9687968, "per": 5.7214742, "a": 18.10815, "inc": 89.59059, "ecc": 0.0, "w": 90.0}
WELBANKS = {
    "t0": 59958.247242129 + 5.72148722,
    "per": 5.72148722,
    "a": 18.03280,
    "inc": 89.564,
    "ecc": 0.054,
    "w": -1.92,
}


def load() -> dict:
    s4 = xr.open_dataset(LCFILE)
    return {
        "time": s4.time.values,
        "flux": s4.data.values,
        "err": s4.err.values,
        "mask": s4.mask.values,
        "ld": s4["exotic-ld_quad"].values,
        "ypos": s4.centroid_y.values,
        "ywidth": s4.centroid_sy.values,
        "wave_low": s4.wave_low.values,
        "wave_hi": s4.wave_hi.values,
    }


def production() -> pd.DataFrame:
    """Production emcee and its Powell start, per channel, as compare.py reads them."""
    rows = []
    for f in sorted((VISIT / "mirimage/Stage5_pub").glob("chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv")):
        ch = int(f.stem.rsplit("_ch", 1)[1])
        t = pd.read_csv(f).set_index("Parameter")
        lsq = pd.read_csv(f.with_name(f.name.replace("emcee_fitparams", "emcee_lsq_fitparams"))).set_index("Parameter")
        rp = t.loc["rp", "50th"]
        e = 0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"])
        rows.append(
            {
                "ch": ch,
                "rp": rp,
                "depth": rp**2,
                "err": 2 * rp * e,
                "rp_lsq": lsq.loc["rp", "Mean"],
                "r1": t.loc["r1", "50th"],
                "r1_16": t.loc["r1", "16th"],
                "r1_84": t.loc["r1", "84th"],
                "r1_lsq": lsq.loc["r1", "Mean"],
                "scatter_mult": t.loc["scatter_mult", "50th"],
            }
        )
    o = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    edges = np.loadtxt(VISIT / "mirimage/bins_pub.txt")
    o["wave_low"], o["wave_hi"] = edges[:, 0], edges[:, 1]
    o["wave"] = edges.mean(1)
    return o


def reference(path: Path = PINNED) -> pd.DataFrame:
    """The 34 compared bins of a pinned-style reference: depth and error as compare.py forms them."""
    pub = pd.read_csv(path)
    edges = np.loadtxt(VISIT / "mirimage/bins_pub.txt")
    idx = [
        int(np.flatnonzero((abs(pub.wave_low - lo) < 1e-5) & (abs(pub.wave_hig - hi) < 1e-5))[0]) for lo, hi in edges
    ]
    p = pub.loc[idx].reset_index(drop=True)
    rp = p["rp/rs"].to_numpy()
    return pd.DataFrame(
        {
            "depth": rp**2,
            "err": 2 * rp * 0.5 * (p["rp/rs_err_low"] + p["rp/rs_err_hih"]).to_numpy(),
            "wave": 0.5 * (edges[:, 0] + edges[:, 1]),
        }
    )


def bar(d1, e1, d2, e2, wave) -> dict:
    """compare.py group_bar on depths d1 (ours) against d2 (reference), errors e1, e2 (depth units)."""
    d1, e1, d2, e2, wave = (np.asarray(a, float) for a in (d1, e1, d2, e2, wave))
    sigma = np.hypot(e1, e2)
    w = 1 / sigma**2
    off = np.sum(w * (d1 - d2)) / np.sum(w)
    diff = d1 - off - d2
    resid = diff / sigma
    x = wave - wave.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1 / sigma, cov="unscaled")
    chi2 = np.sum(((diff - np.polyval(coef, x)) / sigma) ** 2) / (len(x) - 2)
    return {
        "median": float(np.median(np.abs(resid))),
        "frac2": float(np.mean(np.abs(resid) > 2)),
        "ratio": float(np.median(e1 / e2)),
        "offset_ppm": off * 1e6,
        "slope_ppm_um": coef[0] * 1e6,
        "slope_sig": float(abs(coef[0]) / np.sqrt(cov[0, 0] * chi2)),
        "chi2_line": float(chi2),
        "resid": resid,
    }


def fit_channel(
    t, f, e, *, ld, orb, poly=1, ramp=True, r1_bounds=(5.0, 100.0), ld_free=False, ypos=None, ywidth=None, t_ramp0=None
):
    """Weighted least squares of one light curve; returns depth, error, fitted values and residual rms."""
    params = batman.TransitParams()
    params.t0, params.per, params.rp, params.a, params.inc = orb["t0"], orb["per"], 0.143, orb["a"], orb["inc"]
    params.ecc, params.w, params.limb_dark, params.u = orb["ecc"], orb["w"], "quadratic", list(ld)
    bm = batman.TransitModel(params, t)
    tp = t - t.mean()
    tr = t - (t[0] if t_ramp0 is None else t_ramp0)
    norm = np.median(f)
    f, e = f / norm, e / norm
    regs = [r - r.mean() for r in (ypos, ywidth) if r is not None]
    names = (
        ["rp"]
        + [f"c{i}" for i in range(poly + 1)]
        + (["r0", "r1"] if ramp else [])
        + (["q1", "q2"] if ld_free else [])
        + [f"d{i}" for i in range(len(regs))]
    )
    p0 = {"rp": 0.143, "c0": 1.0, "r0": 1e-3, "r1": 40.0, "q1": 0.2, "q2": 0.3}
    lo = {"rp": 0.05, "c0": 0.9, "r0": -0.05, "r1": r1_bounds[0], "q1": 0.0, "q2": 0.0}
    hi = {"rp": 0.25, "c0": 1.1, "r0": 0.05, "r1": r1_bounds[1], "q1": 1.0, "q2": 1.0}
    if ld_free:  # start at the fixed model coefficients, in Kipping (2013) form
        u1, u2 = ld
        p0["q1"] = float(np.clip((u1 + u2) ** 2, 1e-4, 1 - 1e-4))
        p0["q2"] = float(np.clip(u1 / (2 * (u1 + u2)), 1e-4, 1 - 1e-4))
    x0 = [p0.get(n, 0.0) for n in names]
    lb = [lo.get(n, -np.inf) for n in names]
    ub = [hi.get(n, np.inf) for n in names]
    ix = {n: i for i, n in enumerate(names)}

    def model(p):
        params.rp = p[0]
        if ld_free:
            sq = np.sqrt(p[ix["q1"]])
            params.u = [2 * sq * p[ix["q2"]], sq * (1 - 2 * p[ix["q2"]])]
        cs = [p[ix[f"c{i}"]] for i in range(poly + 1)]
        m = bm.light_curve(params) * np.polyval(cs[::-1], tp)
        if ramp:
            m = m * (1 + p[ix["r0"]] * np.exp(-p[ix["r1"]] * tr))
        for i, r in enumerate(regs):
            m = m * (1 + p[ix[f"d{i}"]] * r)
        return m

    r = least_squares(
        lambda p: (f - model(p)) / e,
        x0,
        bounds=(lb, ub),
        x_scale="jac",
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
        max_nfev=20000,
    )
    dof = len(f) - len(x0)
    chi2 = np.sum(r.fun**2) / dof
    cov = np.linalg.pinv(r.jac.T @ r.jac) * chi2
    rp, srp = r.x[0], np.sqrt(cov[0, 0])
    out = {
        "depth": rp**2,
        "err": 2 * rp * srp,
        "rms_ppm": float(np.std(f - model(r.x)) * 1e6),
        "scatter_mult": float(np.sqrt(chi2)),
    }
    out.update({n: float(v) for n, v in zip(names, r.x, strict=True)})
    if ld_free:
        sq = np.sqrt(r.x[ix["q1"]])
        out["u1"], out["u2"] = 2 * sq * r.x[ix["q2"]], sq * (1 - 2 * r.x[ix["q2"]])
    return out


def run(
    data, *, clip=CLIP, ld=None, orb=OURS, channels=None, flux=None, err=None, mask=None, decor=False, **kw
) -> pd.DataFrame:
    """Fit every channel; `flux`, `err`, `mask` replace the Stage 4 arrays (row-shift tests); `decor` adds the
    linear trace position and width terms."""
    flux = data["flux"] if flux is None else flux
    err = data["err"] if err is None else err
    mask = data["mask"] if mask is None else mask
    ld = data["ld"] if ld is None else ld
    out = []
    t_all = data["time"]
    for ch in range(flux.shape[0]) if channels is None else channels:
        keep = np.logical_not(mask[ch]) & np.isfinite(flux[ch])
        keep[:clip] = False
        extra = {k: data[k][keep] for k in ("ypos", "ywidth")} if decor else {}
        res = fit_channel(
            t_all[keep], flux[ch][keep], err[ch][keep], ld=ld[ch], orb=orb, t_ramp0=t_all[clip], **extra, **kw
        )
        res["ch"] = ch
        out.append(res)
    return pd.DataFrame(out)
