"""TOI-1130b: depth errors from fitting each detector column and binning the spectrum, against
fitting the binned light curve.

Barat et al. 2026 (arXiv 2605.02036) fitted the light curves at native resolution and binned the
transmission spectrum to 50 pixels. This reduction bins the light curves first. If part of the noise
is shared by neighbouring columns, the first way gives smaller errors than the data support. Both
are done here by least squares on the kept Stage 3 spectra and the published bins, orbit and limb
darkening fixed, each depth error scaled by its light curve's residual scatter.

usage: native_then_bin.py REDUCTION_DIR PERIOD_D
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


def fit(time, flux, u):
    """Depth and its error (ppm) of one light curve, by least squares with the orbit fixed."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = orbit["t0_bmjd"], period_d, 0.05, orbit["a_rs"], orbit["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    model = batman.TransitModel(p, time)
    tc = time - time.mean()

    def resid(x):
        p.rp = x[0]
        return (x[1] + x[2] * tc) * model.light_curve(p) - flux

    # batman's own error is near 1e-6, so the default difference step is too small for a usable Jacobian
    res = least_squares(resid, [0.05, 1.0, 0.0], diff_step=1e-3)
    cov = np.linalg.inv(res.jac.T @ res.jac) * np.var(res.fun, ddof=3)
    return 1e6 * res.x[0] ** 2, 1e6 * 2 * abs(res.x[0]) * np.sqrt(cov[0, 0])


for det in ("nrs1", "nrs2"):
    (spec,) = glob.glob(f"{reduction}/{det}/Stage3/S3_*/ap*/S3_*SpecData.h5")
    (lc,) = glob.glob(f"{reduction}/{det}/Stage4_pub/S4_*/ap*/S4_*LCData.h5")
    with h5py.File(spec) as f:  # big-endian in the file: batman needs native floats
        time, flux, wave = (np.array(f[k], np.float64) for k in ("time", "optspec", "wave_1d"))
    with h5py.File(lc) as f:
        ld = np.array(f["exotic-ld_quad"], np.float64)
    edges = np.atleast_2d(np.loadtxt(f"{reduction}/{det}/bins_pub.txt"))
    good_time = np.isfinite(flux).mean(1) > 0.9
    time, flux = time[good_time], flux[good_time]
    ratio, shift = [], []
    for (lo, hi), u in zip(edges, ld):
        cols = np.flatnonzero((wave >= lo) & (wave < hi) & np.isfinite(flux).all(0) & (np.nanmedian(flux, 0) > 0))
        d_bin, e_bin = fit(time, flux[:, cols].sum(1) / np.median(flux[:, cols].sum(1)), u)
        native = np.array([fit(time, flux[:, c] / np.median(flux[:, c]), u) for c in cols])
        w = 1 / native[:, 1] ** 2
        ratio.append(e_bin / w.sum() ** -0.5)
        shift.append((d_bin - np.sum(w * native[:, 0]) / w.sum()) / e_bin)
    print(
        f"{det}: {len(ratio)} bins; error of the binned light curve over error of the binned native spectrum: "
        f"median {np.median(ratio):.2f} (16-84 %: {np.percentile(ratio, 16):.2f}-{np.percentile(ratio, 84):.2f}); "
        f"depth difference between the two ways: rms {np.std(shift):.2f} of the binned-light-curve error"
    )
