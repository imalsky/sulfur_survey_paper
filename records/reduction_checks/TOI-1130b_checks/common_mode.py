"""TOI-1130b: how much smaller the depth errors get with the common-mode (divide-white) method.

Barat et al. 2026 (arXiv 2605.02036) took their published spectrum from the common-mode method:
each spectroscopic light curve is divided by (white light curve / its best-fit transit model)
before the fit. This reduction fits each bin directly. Both are done here by least squares on the
kept Stage 4 light curves on the published bins, with the orbit and limb darkening fixed as in
Stage 5; a depth error is the fit covariance scaled by the residual scatter, which is what a
fitted error multiplier gives. Prints the median error ratio, direct over common mode.

usage: common_mode.py REDUCTION_DIR PERIOD_D
"""

import glob
import json
import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

reduction, period_d = sys.argv[1], float(sys.argv[2])
orbit = json.load(open(f"{reduction}/orbit.json"))


def transit(time, rp, u):
    """Return the quadratic limb-darkened transit light curve at the given times, radius ratio and coefficients."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = orbit["t0_bmjd"], period_d, rp, orbit["a_rs"], orbit["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    return batman.TransitModel(p, time).light_curve(p)


def fit(time, flux, u):
    """Depth (ppm), its error (ppm) and the residual scatter (ppm) of one light curve."""
    tc = time - time.mean()
    # batman's own error is near 1e-6, so the default difference step is too small for a usable Jacobian
    res = least_squares(lambda x: (x[1] + x[2] * tc) * transit(time, x[0], u) - flux, [0.05, 1.0, 0.0], diff_step=1e-3)
    scatter = np.std(res.fun, ddof=3)
    cov = np.linalg.inv(res.jac.T @ res.jac) * scatter**2
    return 1e6 * res.x[0] ** 2, 1e6 * 2 * res.x[0] * np.sqrt(cov[0, 0]), 1e6 * scatter, res


for det in ("nrs1", "nrs2"):
    (path,) = glob.glob(f"{reduction}/{det}/Stage4_pub/S4_*/ap*/S4_*LCData.h5")
    with h5py.File(path) as f:
        # the file stores time big-endian, which batman reads as garbage: convert to native floats
        time, data, mask = np.array(f["time"], np.float64), np.array(f["data"], np.float64), np.array(f["mask"], bool)
        white, ld, ld_white = (
            np.array(f["flux_white"]),
            np.array(f["exotic-ld_quad"]),
            np.array(f["exotic-ld_quad_white"])[0],
        )
    good = np.isfinite(white) & np.isfinite(data).all(0) & np.logical_not(mask.any(0))
    time, data, white = time[good], data[:, good], white[good]
    white = white / np.median(white)
    *_, white_scatter, res = fit(time, white, ld_white)
    common = white / (res.fun + white)  # white light curve over its best-fit model
    rows = []
    for flux, u in zip(data, ld):
        flux = flux / np.median(flux)
        rows.append(fit(time, flux, u)[:3] + fit(time, flux / common, u)[:3])
    r = np.array(rows)
    print(
        f"{det}: {len(r)} bins, {good.sum()} integrations, white scatter {white_scatter:.0f} ppm; median depth error "
        f"direct {np.median(r[:, 1]):.0f} ppm, common mode {np.median(r[:, 4]):.0f} ppm, ratio "
        f"{np.median(r[:, 1] / r[:, 4]):.2f}; depth difference direct minus common mode: median "
        f"{np.median(r[:, 0] - r[:, 3]):+.0f} ppm, rms {np.std(r[:, 0] - r[:, 3]):.0f} ppm"
    )
