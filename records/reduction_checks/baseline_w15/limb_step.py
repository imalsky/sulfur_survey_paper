"""How far does the second limb-darkening coefficient, free or fixed, move the WASP-15b depths?

usage: limb_step.py RUN_DIR ARM      (RUN_DIR as for lsq_depths.py; the R = 100 light curves of ARM)
The survey holds both quadratic coefficients at the ExoTiC-LD values. The published fits hold u1 there and leave u2
free on NRS1 (fixed on NRS2). Each bin is fitted both ways by least squares, with the recipe of lsq_depths.py; the
change is fixed minus free, in the published bin errors. A second line per detector gives what a free offset
cannot absorb: the slope of the change, the change of the SO2 band (3.95-4.15 um) against the bins beside it
(3.80-3.95 and 4.15-4.30 um), and the depth error of the free fit over that of the fixed fit.
"""

import pathlib
import sys

import batman
import h5py
import numpy as np
import xarray as xr
from scipy.optimize import least_squares

run, arm = pathlib.Path(sys.argv[1]), sys.argv[2]
RECORD = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
PERIOD = 3.7520997  # days, as in the record's parameter files
ORBIT = {"nrs1": (7.5263, 86.1373, 60336.166398), "nrs2": (7.5453, 86.2172, 60336.166484)}  # a/R*, deg, BMJD_TDB
PPM = 1e6

centre, _, _, err_lo, err_hi = np.loadtxt(
    RECORD / "transmission_spectra" / "Eureka_r1" / "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    unpack=True,
)
gap = int(np.argmax(np.diff(centre)))
rows = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}
error = 0.5 * (err_lo + err_hi)


def depth(det: str, t: np.ndarray, y: np.ndarray, u1: float, u2: float, free: bool) -> tuple[float, float, float]:
    """Depth, its least-squares error and u2 of one bin."""
    a, inc, t0 = ORBIT[det]

    def resid(p):
        q = batman.TransitParams()
        q.rp, q.a, q.inc, q.t0, q.per, q.ecc, q.w, q.limb_dark = p[0], a, inc, t0, PERIOD, 0.0, 90.0, "quadratic"
        q.u = [u1, p[3] if free else u2]
        return batman.TransitModel(q, t).light_curve(q) * (p[1] + p[2] * (t - t.mean())) - y

    start, scale = [0.0935, 1.004, 0.0], [1e-3, 1e-3, 1e-3]
    if free:
        fit = least_squares(resid, start + [u2], x_scale=scale + [1e-2], bounds=([0, 0, -1, 0], [1, 2, 1, 1]))
    else:
        fit = least_squares(resid, start, x_scale=scale)
    cov = np.linalg.inv(fit.jac.T @ fit.jac) * np.sum(fit.fun**2) / (t.size - fit.x.size)
    return fit.x[0] ** 2, 2 * fit.x[0] * np.sqrt(cov[0, 0]), fit.x[3] if free else u2


print(
    "det   fixed minus free: mean (ppm, sigma of the mean)   rms (ppm)   largest bin (ppm, sigma, um)   "
    "fitted u2 minus model u2: median, range"
)
with h5py.File(RECORD / "light_curves_and_models" / "Eureka_r1" / "Eureka_WASP-15_R100_lightcurves.h5") as h:
    times = {det: np.array(h[f"{det.upper()}_time"]) for det in ORBIT}
for det in ORBIT:
    index, good = np.arange(times[det].size), np.isfinite(times[det])
    time = np.interp(index, index[good], times[det][good])
    files = sorted((run / det / f"Stage4_{arm}_R100").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)
    with xr.open_dataset(files[-1], engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
    with h5py.File(sorted((run / det / "Stage4_shipped_R100").glob("S4_*/ap*/*LCData.h5"))[-1]) as shipped:
        limb = np.array(shipped["exotic-ld_quad"])
    diff, shift, ratio = [], [], []
    for lc, (u1, u2) in zip(flux, limb):
        ok = np.isfinite(lc) & (lc > 0)
        t, y = time[ok], lc[ok] / np.median(lc[ok])
        fixed, fixed_err, _ = depth(det, t, y, u1, u2, free=False)
        freed, freed_err, fitted = depth(det, t, y, u1, u2, free=True)
        ratio.append(freed_err / fixed_err)
        diff.append(fixed - freed)
        shift.append(fitted - u2)
    diff, shift, err = np.array(diff), np.array(shift), error[rows[det]]
    weight = 1 / err**2
    mean, mean_err = np.sum(weight * diff) / weight.sum(), 1 / np.sqrt(weight.sum())
    worst = int(np.argmax(np.abs(diff / err)))
    print(
        f"{det}  {mean * PPM:+7.1f} {mean / mean_err:+6.2f}                              {diff.std() * PPM:6.1f}      "
        f"{diff[worst] * PPM:+7.1f} {diff[worst] / err[worst]:+5.2f} {centre[rows[det]][worst]:.3f}             "
        f"{np.median(shift):+.3f}, {shift.min():+.3f} to {shift.max():+.3f}"
    )
    wave = centre[rows[det]]
    slope, slope_cov = np.polyfit(wave - wave.mean(), diff, 1, w=1 / err, cov="unscaled")
    line = f"{det}  slope {slope[0] * PPM:+.1f} +- {np.sqrt(slope_cov[0, 0]) * PPM:.1f} ppm/um"
    band, beside = (wave > 3.95) & (wave < 4.15), ((wave > 3.80) & (wave < 3.95)) | ((wave > 4.15) & (wave < 4.30))
    if band.any():
        contrast = diff[band].mean() - diff[beside].mean()
        contrast_err = np.hypot(err[band].mean() / np.sqrt(band.sum()), err[beside].mean() / np.sqrt(beside.sum()))
        line += (
            f"; SO2 band against the bins beside it {contrast * PPM:+.1f} ppm ({contrast / contrast_err:+.2f} sigma, "
            f"{band.sum()} and {beside.sum()} bins)"
        )
    print(line + f"; free over fixed depth error: median {np.median(ratio):.2f}")
