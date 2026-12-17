"""Least-squares depths of two sets of light curves of one detector, on the same bins, and their difference.

usage: pair_depths.py LCDATA_A LCDATA_B ORBIT_JSON DET PERIOD_DAYS OUT_CSV NPROC

LCDATA_A and LCDATA_B are Stage 4 light-curve files of the driver, made from the same visit with one setting
changed. Each channel is fitted with a batman transit times a line in time. The orbit (a/R*, inclination,
mid-transit in BMJD_TDB) is the one in ORBIT_JSON for detector DET, the driver's own white-light fit, and the
limb darkening is each file's model pair, held fixed. The same recipe on both sets leaves only the light
curves as the cause of a depth difference. Depths are in ppm and wavelengths in microns.
"""

import json
import multiprocessing
import pathlib
import sys

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PPM = 1.0e6
EDGE_TOL_UM = 1.0e-6  # both files are on one bin grid
BANDS_UM = 4  # the difference is printed in this many equal bands of the detector's range


def load(path: pathlib.Path) -> tuple[np.ndarray, ...]:
    """Time, normalised flux and error per channel, model limb darkening and bin edges of one file."""
    with xr.open_dataset(path, engine="h5netcdf") as ds:
        time = ds["time"].to_numpy()
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        err = ds["err"].to_numpy()
        limb = ds["exotic-ld_quad"].to_numpy()
        lo, hi = ds["wave_low"].to_numpy(), ds["wave_hi"].to_numpy()
    scale = np.nanmedian(flux, axis=1, keepdims=True)
    return time, flux / scale, err / scale, limb, lo, hi


def depth(args: tuple) -> float:
    """Depth in ppm of one light curve, or NaN when it has no finite point."""
    time, flux, err, limb, orbit, period = args
    good = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if good.sum() < 10 or not np.all(np.isfinite(limb)):
        return float("nan")
    t, f, e = time[good], flux[good], err[good]
    params = batman.TransitParams()
    params.a, params.inc, params.t0 = orbit
    params.per, params.rp, params.ecc, params.w = period, 0.1, 0.0, 90.0
    params.limb_dark, params.u = "quadratic", [float(limb[0]), float(limb[1])]
    model = batman.TransitModel(params, t)
    centre = t.mean()

    def resid(p: np.ndarray) -> np.ndarray:
        params.rp = p[0]
        return (f - model.light_curve(params) * (p[1] + p[2] * (t - centre))) / e

    sol = least_squares(resid, [0.1, 1.0, 0.0], bounds=([0.0, 0.9, -1.0], [0.5, 1.1, 1.0]), x_scale=[0.01, 1e-3, 1e-3])
    return float(sol.x[0] ** 2 * PPM)


def main() -> None:
    """Fit both files, write the table and print the difference by band."""
    if len(sys.argv) != 8:
        raise SystemExit(__doc__)
    a, b = load(pathlib.Path(sys.argv[1])), load(pathlib.Path(sys.argv[2]))
    det, period, nproc = sys.argv[4], float(sys.argv[5]), int(sys.argv[7])
    fitted = json.loads(pathlib.Path(sys.argv[3]).read_text())["detectors"][det]
    orbit = (fitted["a_rs"], fitted["inc"], fitted["t0_bmjd"])
    if a[4].shape != b[4].shape or max(np.abs(a[4] - b[4]).max(), np.abs(a[5] - b[5]).max()) > EDGE_TOL_UM:
        raise ValueError(f"the two files are on different bins: {a[4].shape} and {b[4].shape}")
    with multiprocessing.Pool(nproc) as pool:
        da, db = (
            np.array(pool.map(depth, [(s[0], s[1][k], s[2][k], s[3][k], orbit, period) for k in range(len(s[4]))]))
            for s in (a, b)
        )
    lo, hi = a[4], a[5]
    table = pd.DataFrame({"wave_low": lo, "wave_hig": hi, "a_ppm": da, "b_ppm": db, "a_minus_b_ppm": da - db})
    table.to_csv(sys.argv[6], index=False, float_format="%.3f")
    mid, diff = 0.5 * (lo + hi), da - db
    ok = np.isfinite(diff)
    slope, cov = np.polyfit(mid[ok] - mid[ok].mean(), diff[ok], 1, cov=True)
    print(f"{det}: {int(ok.sum())} of {len(diff)} bins, orbit a/R* {orbit[0]:.4f}, inc {orbit[1]:.4f} deg")
    print(
        f"A minus B: mean {diff[ok].mean():+.1f} +- {diff[ok].std(ddof=1) / np.sqrt(ok.sum()):.1f} ppm, "
        f"rms {diff[ok].std(ddof=1):.1f} ppm, largest {np.abs(diff[ok]).max():.1f} ppm, "
        f"slope {slope[0]:+.1f} +- {np.sqrt(cov[0, 0]):.1f} ppm/um"
    )
    edges = np.linspace(lo.min(), hi.max(), BANDS_UM + 1)
    for x0, x1 in zip(edges[:-1], edges[1:], strict=True):
        m = ok & (mid >= x0) & (mid < x1)
        if m.sum() > 1:
            sem = diff[m].std(ddof=1) / np.sqrt(m.sum())
            print(f"  {x0:.2f}-{x1:.2f} um: {diff[m].mean():+.1f} +- {sem:.1f} ppm ({int(m.sum())} bins)")


if __name__ == "__main__":
    main()
