"""Step 6: four checks on how to read NRS2.

1. Which mu_min their offsets imply: white-band Stagger q per detector, against the free q of their record (s1) and of
   our white light (fitted below with the same model).
2. Their white light against ours: one model (orbit, q1, q2, rp free, c0 + c1 t, spot window masked) on both, with
   errors; the ratio of the two normalised curves in time bins.
3. Controls for the grid: MPS-ATLAS set 1 at the 4500 / 4.5 / 0.0 node and interpolated (trilinear) through the
   same plain ExoTiC-LD path as Stagger, fixed, per detector.
4. An additive flux difference: ours minus theirs against depth / (flux per column), one coefficient for both
   detectors (offsets per detector), and the size of our background from the Stage 3 sky level.

usage: s6_checks.py   (writes logs/s6_checks.log)
"""

import glob
import sys
from pathlib import Path

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

APER_ROWS = 9  # spec_hw 4 (Stage 3 control file): 2 * 4 + 1 rows
ZEN = f"{fl.PAPER}/records/published_spectra/raw/zenodo_10891400"
log = open(fl.LOGS / "s6_checks.log", "w")


def say(*a):
    """Print to the terminal and the log."""
    print(*a)
    print(*a, file=log)


def white_fit(t, f, e, keep):
    """Orbit, rp, q1, q2, c0, c1 free; returns values, errors (chi2/dof scaled) and the model."""
    tl = t - t[keep].mean()
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = (
        60118.4489,
        fl.PER,
        18.1,
        89.6,
        0,
        90,
        0.144,
        "quadratic",
        [0.1, 0.2],
    )
    m = batman.TransitModel(p, t)
    med = np.nanmedian(f[keep])

    def model(x):
        p.t0, p.a, p.inc, p.rp = x[:4]
        p.u = list(fl.q_to_u(np.array(x[4:6])))
        return m.light_curve(p) * (x[6] + x[7] * tl)

    r = least_squares(
        lambda x: ((f / med - model(x)) / (e / med))[keep],
        [60118.4489, 18.1, 89.6, 0.144, 0.08, 0.2, 1, 0],
        bounds=([60118.40, 10, 85, 0.1, 0, 0, 0.9, -1], [60118.50, 30, 90, 0.2, 1, 1, 1.1, 1]),
        x_scale="jac",
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
    )
    cov = np.linalg.inv(r.jac.T @ r.jac) * np.sum(r.fun**2) / (len(r.fun) - len(r.x))
    return r.x, np.sqrt(np.diag(cov)), model(r.x), f / med


D = pd.read_csv(f"{ZEN}/Sing_2024_Fig1_WASP107b_white_light_curve_data.csv")
tz = D.iloc[:, 0].to_numpy() - 2400000.5
say("1-2. White light, one model on both (spot window masked, their 800-836 = our 803-839)")
for det in ("nrs1", "nrs2"):
    lc = fl.load(det)
    t, f, e = lc["t"][fl.TRIM :], lc["white"][fl.TRIM :], lc["white_err"][fl.TRIM :]
    keep = np.ones(len(t), bool)
    keep[800:837] = False
    xo, eo, mo, fo = white_fit(t, f, e, keep & np.isfinite(f))
    fz, ez = D[f"{det.upper()}_wlc_flux"].to_numpy(), D[f"{det.upper()}_wlc_flux_err"].to_numpy()
    xt, et, mt, ft = white_fit(tz, fz, ez, keep)
    for tag, x, er in (("ours  ", xo, eo), ("theirs", xt, et)):
        say(
            f"  {det} {tag}: a/R* {x[1]:.3f}+-{er[1]:.3f} inc {x[2]:.3f}+-{er[2]:.3f} rp {x[3]:.5f}+-{er[3]:.5f} "
            f"q1 {x[4]:.4f}+-{er[4]:.4f} q2 {x[5]:.4f}+-{er[5]:.4f}"
        )
    band = [(lc["wave_low"].min(), lc["wave_hi"].max())]
    for mu in (0.1, 0.0):
        qs = fl.u_to_q(fl.stagger_u(lc, mu, bands=band))[0]
        say(
            f"  {det} white-band Stagger mu_min {mu}: q1 {qs[0]:.4f} q2 {qs[1]:.4f}; their free q minus it "
            f"{xt[4] - qs[0]:+.4f} {xt[5] - qs[1]:+.4f}; ours minus it {xo[4] - qs[0]:+.4f} {xo[5] - qs[1]:+.4f} "
            f"(paper {fl.Q_OFFSET_SING[0]:+.4f} {fl.Q_OFFSET_SING[1]:+.4f})"
        )
    # ratio of the normalised curves, each divided by its own baseline
    bo = fo / (xo[6] + xo[7] * (t - t[keep].mean()))
    bt = ft / (xt[6] + xt[7] * (tz - tz[keep].mean()))
    ratio = bo / bt - 1
    tm = 0.5 * (xo[0] + xt[0])
    hrs = (t - tm) * 24
    edges = np.array([-3.2, -2.0, -1.37, -1.25, -1.0, -0.5, 0.0, 0.5, 1.0, 1.25, 1.37, 2.0, 3.3])
    cells = []
    for a, b in zip(edges[:-1], edges[1:]):
        k = (hrs >= a) & (hrs < b) & keep & np.isfinite(ratio)
        sem = np.std(ratio[k]) / np.sqrt(k.sum()) * 1e6
        cells.append(f"[{a:+.2f},{b:+.2f}) {np.mean(ratio[k]) * 1e6:+.0f}+-{sem:.0f}")
    say(f"  {det} ours/theirs - 1 (each baseline removed) by hours from mid-transit, ppm: " + "; ".join(cells))

say("\n3. MPS-ATLAS set 1 through the plain path (fixed), slope against Sing")
for det in ("nrs1", "nrs2"):
    lc = fl.load(det)
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    for name, grid in (
        ("mps1 node 4500/4.5/0.0", ("mps1", 0.0, 4500, 4.5, "nearest")),
        ("mps1 trilinear 4425/4.633/0.02", ("mps1", 0.02, 4425, 4.633, "trilinear")),
    ):
        try:
            u = fl.stagger_u(lc, 0.1, grid=grid)
        except (ValueError, FileNotFoundError, OSError) as err:
            say(f"  {det} {name}: not computed ({err})")
            continue
        res = fl.run_case(det, u, fl.OURS[det], fl.keep_mask(len(lc["t"])), lc=lc)
        s = fl.bar(prod.wave.to_numpy(), res.d.to_numpy(), prod.e.to_numpy(), dp, ep)
        du = u - lc["ld_quad"]
        say(
            f"  {det} {name}: slope {s['slope']:+.1f} ({s['n_sigma']:.2f}), offset {s['offset']:+.1f}; u minus "
            f"production: u1 {du[:, 0].mean():+.4f} (max {np.abs(du[:, 0]).max():.4f}), u2 {du[:, 1].mean():+.4f}"
        )

say("\n4. Additive flux difference")
X, Y, W, G = [], [], [], []
for i, det in enumerate(("nrs1", "nrs2")):
    lc = fl.load(det)
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    s = fl.bar(prod.wave.to_numpy(), prod.d.to_numpy(), prod.e.to_numpy(), dp, ep)
    s3f = glob.glob(f"{fl.TOP}/{det}/Stage3/S3_*/ap4_bg8/*_SpecData.h5")[0]
    d3 = xr.open_dataset(s3f, engine="h5netcdf")
    w1, flux, sky = d3.wave_1d.values, np.nanmedian(d3.optspec.values, axis=0), np.nanmedian(d3.skylev.values, axis=0)
    d3.close()
    fcol, frac = [], []
    for lo, hi in zip(prod.wave_low, prod.wave_hi):
        k = (w1 >= lo) & (w1 < hi)
        fcol.append(np.mean(flux[k]))
        frac.append(APER_ROWS * np.sum(sky[k]) / np.sum(flux[k]))
    fcol, frac = np.array(fcol), np.array(frac)
    say(
        f"  {det}: our subtracted background in the aperture / flux, per bin: median {np.median(frac):+.2e}, "
        f"blue {frac[0]:+.2e}, red {frac[-1]:+.2e}; depth change if it were all wrong: "
        f"{np.median(frac) * 20600:+.1f} ppm "
        f"(range {frac.min() * 20600:+.1f} to {frac.max() * 20600:+.1f})"
    )
    X.append(prod.d.to_numpy() / fcol)
    Y.append(s["diff"])
    W.append(1 / np.hypot(prod.e, ep).to_numpy())
    G.append(np.full(len(fcol), i))
x, y, w, g = (np.concatenate(v) for v in (X, Y, W, G))
A = np.column_stack([x, g == 0, g == 1]) * w[:, None]
beta, *_ = np.linalg.lstsq(A, y * w, rcond=None)
say(
    f"  one coefficient, both detectors: diff = beta * depth / (flux per column) + offsets: beta {beta[0]:+.3e} "
    f"(counts per column, i.e. theirs carries {-beta[0] / APER_ROWS:+.3e} more per pixel than ours)"
)
for i, det in enumerate(("nrs1", "nrs2")):
    k = g == i
    Ai = np.column_stack([x[k], np.ones(k.sum())]) * w[k, None]
    bi, *_ = np.linalg.lstsq(Ai, y[k] * w[k], rcond=None)
    corr = y[k] - beta[0] * x[k]
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    s = fl.bar(prod.wave.to_numpy(), prod.d.to_numpy() - beta[0] * x[k], prod.e.to_numpy(), dp, ep)
    si = fl.bar(prod.wave.to_numpy(), prod.d.to_numpy() - bi[0] * x[k], prod.e.to_numpy(), dp, ep)
    say(
        f"  {det}: own beta {bi[0]:+.3e}; slope after the common beta {s['slope']:+.1f} ({s['n_sigma']:.2f}), "
        f"after its own {si['slope']:+.1f} ({si['n_sigma']:.2f}); corr(x, wavelength) "
        f"{np.corrcoef(x[k], prod.wave)[0, 1]:+.3f}; rms {np.std(y[k]):.1f} -> {np.std(corr):.1f}"
    )
log.close()
