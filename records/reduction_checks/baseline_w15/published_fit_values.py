"""Recover the transit parameters behind the published WASP-15b spectroscopic fits.

usage: published_fit_values.py RUN_DIR GRID
The record stores the fitted transit model of every bin. A batman model is fitted to each (noiseless) model curve,
which returns the radius ratio, the orbit and the limb darkening that the published Stage 5 used. The depths are
compared with the published spectrum, and u1 and u2 with our own Stage 4 ExoTiC-LD values for the same bins.
"""

import pathlib
import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

run, grid = pathlib.Path(sys.argv[1]), sys.argv[2]
RECORD = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
SPECTRUM = {
    "R100": "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    "R400": "WASP-15b_Eureka_transmsission_spectrum_R400_17July24.dat",
}
PERIOD = 3.7520997  # days, as in the record's parameter files
PPM = 1e6
SCALE = [1e-3, 1e-2, 1e-2, 1e-4, 1e-2, 1e-2]


def transit(p, time):
    """Return the batman light curve at times time for parameters p = (rp, a/R*, inclination, t0, u1, u2)."""
    q = batman.TransitParams()
    q.rp, q.a, q.inc, q.t0, u1, u2 = p
    q.per, q.ecc, q.w, q.limb_dark, q.u = PERIOD, 0.0, 90.0, "quadratic", [u1, u2]
    return batman.TransitModel(q, time).light_curve(q)


centre, _, depth, err_lo, err_hi = np.loadtxt(
    RECORD / "transmission_spectra" / "Eureka_r1" / SPECTRUM[grid], unpack=True
)
gap = int(np.argmax(np.diff(centre)))
rows = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}
with h5py.File(RECORD / "light_curves_and_models" / "Eureka_r1" / f"Eureka_WASP-15_{grid}_lightcurves.h5") as h:
    for det in ("nrs1", "nrs2"):
        models, time = np.array(h[f"{det.upper()}_transit_models"]), np.array(h[f"{det.upper()}_time"])
        index = np.arange(time.size)
        good = np.isfinite(time)
        time = np.interp(index, index[good], time[good])  # the published time is NaN where an integration was masked
        stage4 = sorted((run / det / f"Stage4_shipped_{grid}").glob("S4_*/ap*/*LCData.h5"))[-1]
        with h5py.File(stage4) as ours:
            limb = np.array(ours["exotic-ld_quad"])
        published, error = depth[rows[det]], 0.5 * (err_lo[rows[det]] + err_hi[rows[det]])
        if models.shape[0] != published.size or limb.shape[0] != published.size:
            raise SystemExit(
                f"{det}: {models.shape[0]} models, {limb.shape[0]} limb-darkening rows, {published.size} published bins"
            )
        fits = []
        for model, (u1, u2) in zip(models, limb):
            ok = np.isfinite(model) & (model > 0)
            fit = least_squares(
                lambda p: transit(p, time[ok]) - model[ok],
                [0.0935, 7.53, 86.17, 60336.1665, u1, u2],
                x_scale=SCALE,
                xtol=1e-15,
                ftol=1e-15,
                gtol=1e-15,
            )
            fits.append(np.append(fit.x, np.std(fit.fun)))
        rp, a, inc, t0, u1, u2, misfit = np.array(fits).T
        d = (rp**2 - published) * PPM
        print(f"{det} {grid}: {rp.size} bins; worst misfit of a recovered model {misfit.max() * PPM:.3f} ppm")
        print(
            f"  depth from the stored models minus the published table: mean {d.mean():.2f} ppm, "
            f"largest {np.abs(d).max():.2f} ppm"
            f" ({np.abs(d / (error * PPM)).max():.3f} of the published error)"
        )
        print(
            f"  a/R* {a.min():.4f} to {a.max():.4f}; inclination {inc.min():.4f} to {inc.max():.4f}; "
            f"t0 {t0.min():.6f} to {t0.max():.6f}"
        )
        print(
            f"  u1 minus our ExoTiC-LD u1: median {np.median(u1 - limb[:, 0]):+.4f}, "
            f"largest {np.abs(u1 - limb[:, 0]).max():.4f}"
        )
        print(
            f"  u2 minus our ExoTiC-LD u2: median {np.median(u2 - limb[:, 1]):+.4f}, "
            f"largest {np.abs(u2 - limb[:, 1]).max():.4f}, scatter {np.std(u2 - limb[:, 1]):.4f}"
        )
