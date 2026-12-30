"""Depths from one fixed fit recipe, applied to the published WASP-15b light curves and to ours.

usage: lsq_depths.py RUN_DIR GRID [DET:ARM ...]
Every bin gets a least-squares fit of a batman transit times a line in time, with the orbit the published fits held
(recovered by published_fit_values.py) and u1 from ExoTiC-LD; u2 is free on NRS1 and fixed on NRS2, as published.
The same recipe on both sets of light curves leaves only the light curves as the cause of a depth difference.
"""

import pathlib
import sys

import batman
import h5py
import numpy as np
import xarray as xr
from scipy.optimize import least_squares

run, grid, arms = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
RECORD = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
SPECTRUM = {
    "R100": "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    "R400": "WASP-15b_Eureka_transmsission_spectrum_R400_17July24.dat",
}
PERIOD = 3.7520997  # days, as in the record's parameter files
PPM = 1e6
ORBIT = {"nrs1": (7.5263, 86.1373, 60336.166398), "nrs2": (7.5453, 86.2172, 60336.166484)}  # a/R*, deg, BMJD_TDB
FREE_U2 = {"nrs1": True, "nrs2": False}


def depths(det: str, time: np.ndarray, flux: np.ndarray, limb: np.ndarray) -> np.ndarray:
    """Return the depth of every light curve in flux from the least-squares fit recipe for detector det."""
    a, inc, t0 = ORBIT[det]
    out = []
    for lc, (u1, u2) in zip(flux, limb):
        ok = np.isfinite(lc) & (lc > 0)
        t, y = time[ok], lc[ok] / np.median(lc[ok])

        def resid(p):
            q = batman.TransitParams()
            q.rp, q.a, q.inc, q.t0, q.per, q.ecc, q.w, q.limb_dark = p[0], a, inc, t0, PERIOD, 0.0, 90.0, "quadratic"
            q.u = [u1, p[3] if FREE_U2[det] else u2]
            return batman.TransitModel(q, t).light_curve(q) * (p[1] + p[2] * (t - t.mean())) - y

        start, scale = [0.0935, 1.004, 0.0], [1e-3, 1e-3, 1e-3]
        if FREE_U2[det]:
            fit = least_squares(resid, start + [u2], x_scale=scale + [1e-2], bounds=([0, 0, -1, 0], [1, 2, 1, 1]))
        else:
            fit = least_squares(resid, start, x_scale=scale)
        out.append(fit.x[0] ** 2)
    return np.array(out)


centre, _, depth, err_lo, err_hi = np.loadtxt(
    RECORD / "transmission_spectra" / "Eureka_r1" / SPECTRUM[grid], unpack=True
)
gap = int(np.argmax(np.diff(centre)))
rows = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}
print(f"{'light curves':22s} det   minus the published table: mean ppm   rms ppm  median |diff|/err   max")
fitted_published = {}
with h5py.File(RECORD / "light_curves_and_models" / "Eureka_r1" / f"Eureka_WASP-15_{grid}_lightcurves.h5") as h:
    for det in sorted({spec.split(":")[0] for spec in arms}):
        time = np.array(h[f"{det.upper()}_time"])
        index, good = np.arange(time.size), np.isfinite(time)
        time = np.interp(index, index[good], time[good])  # the published time is NaN where an integration was masked
        with h5py.File(sorted((run / det / f"Stage4_shipped_{grid}").glob("S4_*/ap*/*LCData.h5"))[-1]) as ours:
            limb = np.array(ours["exotic-ld_quad"])
        fitted_published[det] = (time, limb, depths(det, time, np.array(h[f"{det.upper()}_light_curves"]), limb))


def report(label: str, det: str, d: np.ndarray) -> None:
    """Print how depths d differ from the published table: mean, rms, |diff|/err, and the pass-bar form."""
    error = 0.5 * (err_lo[rows[det]] + err_hi[rows[det]])
    diff = d - depth[rows[det]]
    z = np.abs(diff / error)
    print(f"{label:22s} {det}  {diff.mean() * PPM:35.1f} {diff.std() * PPM:9.1f} {np.median(z):18.3f} {z.max():5.2f}")
    # The survey's pass bar removes one constant offset per detector and divides by both errors in quadrature;
    # no error of ours exists here, so the published error stands in for it.
    weight = 1 / error**2
    left = diff - np.sum(weight * diff) / np.sum(weight)
    bar = np.abs(left) / (np.sqrt(2) * error)
    slope = np.polyfit(centre[rows[det]], left, 1, w=1 / error)[0]
    print(
        f"{'':22s}       after one constant offset: median |resid| {np.median(bar):.3f}, "
        f"beyond 2: {np.mean(bar > 2):.2f},"
        f" slope {slope * PPM:+.1f} ppm/um"
    )


for det in fitted_published:
    report("published", det, fitted_published[det][2])
for spec in arms:
    det, arm = spec.split(":")
    time, limb, _ = fitted_published[det]
    files = sorted((run / det / f"Stage4_{arm}_{grid}").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)
    with xr.open_dataset(files[-1], engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
    ours_depths = depths(det, time, flux, limb)
    report(f"ours, {arm}", det, ours_depths)
    np.savetxt(run / f"lsq_depths_{grid}_{det}_{arm}.txt", ours_depths)  # per bin, for recut_compare.py
