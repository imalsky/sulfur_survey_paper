"""White-light ratio ours/theirs in time, per detector, and the depth difference under other baselines.

r(t) = (sum of our Stage 4 pub bins) / (sum of their box flux over the same bins), each normalised. A pure depth
difference makes r(t) a transit-shaped dip; a trend that differs makes it a slope or curve. Fits
r = c0 + c1 t + A * (1 - T(t)) / depth with T the published-orbit transit model, prints A (ppm of depth) and
r in 12 time bins. Then refits both white light curves with a quadratic baseline and with a linear baseline plus
our y position (centroid_y), published orbit and Stagger coefficients, to see whether the offset follows the
baseline.

The first argument is the folder where the Zenodo archive is unpacked (unzip of
records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip); it holds WASP-96b_Zenodo/.

usage: white_ratio.py ZEN_PARENT
"""

import glob
import sys
from pathlib import Path

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
FILE_SPLIT = 76  # integrations per archive file (Stage 1 log: 2 files, 152 integrations)
from grid_fit import PUB_ORBIT, PERIOD, RED, ours_lc, stagger_quad, theirs_lc  # noqa: E402


def tmodel(t, rp, u):
    """Quadratic limb-darkened transit of depth rp**2 for the published orbit."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = PUB_ORBIT["t0"], PERIOD, rp, PUB_ORBIT["a"], PUB_ORBIT["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    return batman.TransitModel(p, t).light_curve(p)


def fit(t, y, u, extra):
    """Fit the white-light depth (ppm) with a linear baseline plus the extra regressors."""
    tm = t - t.mean()
    cols = [np.ones_like(t), tm] + extra

    def resid(x):
        base = np.column_stack(cols) @ x[1:]
        return base * tmodel(t, x[0], u) - y

    s = least_squares(resid, [0.119, 1.0, 0.0] + [0.0] * len(extra), xtol=1e-12, ftol=1e-12)
    return s.x[0] ** 2 * 1e6


for det in ("nrs1", "nrs2"):
    o = ours_lc(det)
    th = theirs_lc(det, o["lo"], o["hi"])
    t = o["time"].astype("<f8")
    keep = np.logical_not(o["mask"].any(axis=0))
    fo = np.nansum(o["flux"], axis=0)
    ft = th["flux"].sum(axis=0)
    t, fo, ft = t[keep], fo[keep] / np.median(fo[keep]), ft[keep] / np.median(ft[keep])
    f = h5py.File(glob.glob(f"{RED}/{det}/Stage4_pub/*/ap4_bg8/*LCData.h5")[0])
    ypos = f["centroid_y"][:].astype("<f8")[keep]
    ypos = (ypos - ypos.mean()) / ypos.std()
    u = stagger_quad([o["lo"].min()], [o["hi"].max()])[0]
    shape = 1 - tmodel(t, 0.119, u)
    shape /= shape.max()
    r = fo / ft
    X = np.column_stack([np.ones_like(t), t - t.mean(), shape])
    c, *_ = np.linalg.lstsq(X, r, rcond=None)
    res = r - X @ c
    err = np.sqrt(np.linalg.inv(X.T @ X)[2, 2] * np.var(res))
    print(
        f"{det}: ratio ours/theirs: transit-shaped term {-c[2] * 1e6:+.1f} +- {err * 1e6:.1f} ppm (ours deeper if +), "
        f"slope {c[1] * 1e6:+.1f} ppm/d, rms {res.std() * 1e6:.0f} ppm"
    )
    edges = np.linspace(t.min(), t.max() + 1e-9, 13)
    rb = [np.mean(res[(t >= a) & (t < b)]) * 1e6 for a, b in zip(edges[:-1], edges[1:])]
    print("   residual of that fit in 12 time bins (ppm):", " ".join(f"{v:+.0f}" for v in rb))
    rr = r / np.polyval(np.polyfit(t[shape == 0] - t.mean(), r[shape == 0], 1), t - t.mean())
    rb = [np.mean(rr[(t >= a) & (t < b)] - 1) * 1e6 for a, b in zip(edges[:-1], edges[1:])]
    print("   ratio over a line through out-of-transit points, 12 time bins (ppm):", " ".join(f"{v:+.0f}" for v in rb))
    # The visit is two archive files of 76 integrations: a step at the boundary is nearly degenerate with depth.
    step = (np.flatnonzero(keep) >= FILE_SPLIT).astype(float)
    print(
        f"   integrations kept {keep.sum()}, in-transit (shape > 0) indices {np.flatnonzero(keep)[shape > 0][[0, -1]]}"
    )
    for name, cols in (("line + transit", [shape]), ("line + step", [step]), ("line + transit + step", [shape, step])):
        X = np.column_stack([np.ones_like(t), t - t.mean()] + cols)
        c, *_ = np.linalg.lstsq(X, r, rcond=None)
        res = r - X @ c
        cov = np.linalg.inv(X.T @ X) * np.var(res, ddof=X.shape[1])
        chi2 = np.sum(res**2) / np.var(
            r
            - np.column_stack([np.ones_like(t), t - t.mean(), shape, step])
            @ np.linalg.lstsq(np.column_stack([np.ones_like(t), t - t.mean(), shape, step]), r, rcond=None)[0],
            ddof=4,
        )
        terms = ", ".join(
            f"{lab} {-c[2 + k] * 1e6 if lab == 'transit' else c[2 + k] * 1e6:+.1f} +- "
            f"{np.sqrt(cov[2 + k, 2 + k]) * 1e6:.1f}"
            for k, lab in enumerate(["transit" if col is shape else "step" for col in cols])
        )
        print(f"   ratio fit {name:22s}: {terms} ppm; chi2 {chi2:.1f} for {len(r)} points (scaled to the full model)")
    for name, extra in (
        ("linear", []),
        ("quadratic", [(t - t.mean()) ** 2]),
        ("linear + ypos", [ypos]),
        ("linear + file step", [step]),
    ):
        d_o, d_t = fit(t, fo, u, extra), fit(t, ft, u, extra)
        print(f"   white depth, {name:14s}: ours {d_o:.1f}, theirs {d_t:.1f}, difference {d_o - d_t:+.1f} ppm")
