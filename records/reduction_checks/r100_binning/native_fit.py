"""Fit every detector column of one visit and bin the depths down, against fits of its R = 100 light curves.

Both arms use the production Stage 4 per-column spectra and one recipe: least squares of a batman transit
times a line in time, with the production orbit and each science bin's fixed limb-darkening coefficients.
  direct: the mean of a bin's columns per integration, clipped as Stage 4 clips it, then one fit per bin.
  native: each column clipped the same way and fitted; depths averaged in the bin by inverse variance, and by
          flux (the weights a mean of the columns gives to first order).
  common: both again on one mask per bin (the union of the direct and the column masks): no clipping effect.
It tests the order of binning and fitting. With a shared orbit, limb darkening and baseline form the fit is
close to linear in depth, so the flux-weighted arm agrees with the direct one to first order by construction.
Not tested: limb darkening that varies inside a bin, the production sampler on single columns, anything the
arms share. Errors assume independent integrations and columns.

Usage: native_fit.py PLANET DET NPROC OUT_CSV   (the planet folder in data/inhouse_reductions; nrs1 or nrs2)
"""

import glob
import json
import pathlib
import sys
from multiprocessing import Pool

import batman
import numpy as np
import pandas as pd
import xarray as xr
from eureka.lib import clipping
from scipy.optimize import least_squares

REDUCTIONS = pathlib.Path(__file__).resolve().parents[3] / "data/inhouse_reductions"
SIGMA, BOX_WIDTH, MAXITERS, BOUNDARY = 5, 5, 10, "fill"  # Stage 4's clip of a binned light curve (templates/S4.ecf)
REBUILD_TOLERANCE = 1e-5  # the spectra are stored in single precision
PPM = 1e6


class NoLog:
    """Stands in for the Eureka! log the clipping function writes to."""

    def writelog(self, *args, **kwargs) -> None:
        """Drop the message."""


def clip(series: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Return the mask of one time series after Stage 4's sigma clip (True is masked)."""
    found = clipping.clip_outliers(
        series, NoLog(), 0.0, mask=mask, sigma=SIGMA, box_width=BOX_WIDTH, maxiters=MAXITERS, boundary=BOUNDARY,
        fill_value="mask",
    )[1]  # fmt: skip
    return mask | np.ma.filled(found, True).astype(bool)


def one(pattern: str) -> str:
    """Return the single path that matches pattern."""
    hits = glob.glob(pattern)
    if len(hits) != 1:
        raise FileNotFoundError(f"expected one match of {pattern}, found {len(hits)}")
    return hits[0]


def fit(job: tuple) -> tuple[float, float, float]:
    """Least-squares depth of one light curve: (depth, its error, the median flux), depth and error as fractions."""
    time, flux, masked, orbit, limb = job
    ok = np.logical_not(masked) & np.isfinite(flux)
    t, level = time[ok], float(np.median(flux[ok]))
    y = flux[ok] / level
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.limb_dark, q.u, q.rp = "quadratic", [float(limb[0]), float(limb[1])], orbit["rp"]
    model = batman.TransitModel(q, t)
    t_local = t - t.mean()

    def resid(p: np.ndarray) -> np.ndarray:
        q.rp = p[0]
        return model.light_curve(q) * (p[1] + p[2] * t_local) - y

    sol = least_squares(resid, [orbit["rp"], 1.0, 0.0], x_scale=[1e-3, 1e-3, 1e-3])
    if not sol.success or sol.x[0] <= 0:
        raise RuntimeError(f"the fit failed: {sol.message}, rp {sol.x[0]}")
    cov = np.linalg.inv(sol.jac.T @ sol.jac) * np.sum(sol.fun**2) / (y.size - 3)
    return sol.x[0] ** 2, 2.0 * sol.x[0] * float(np.sqrt(cov[0, 0])), level


def trend(wave: np.ndarray, diff: np.ndarray) -> tuple[float, float, float, float]:
    """Mean and slope of diff against wave with their errors, from the scatter about the line."""
    x = wave - wave.mean()
    slope = float(np.sum(x * diff) / np.sum(x * x))
    scatter = float(np.std(diff - diff.mean() - slope * x, ddof=2))
    return float(diff.mean()), scatter / np.sqrt(diff.size), slope, scatter / float(np.sqrt(np.sum(x * x)))


def rms(x: np.ndarray) -> float:
    """Root mean square of x."""
    return float(np.sqrt(np.mean(x**2)))


def main() -> None:
    """Fit the arms of one detector and write the per-bin table."""
    planet, det, nproc, out_csv = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    top = REDUCTIONS / planet
    stage4 = one(str(top / det / "Stage4_sci" / "*" / "*"))
    spec = xr.open_dataset(one(stage4 + "/*_SpecData.h5"), engine="h5netcdf")
    lc = xr.open_dataset(one(stage4 + "/*_LCData.h5"), engine="h5netcdf")
    fitted = json.loads((top / "orbit.json").read_text())["detectors"][det]
    lines = pathlib.Path(one(str(top / "ecf" / det / "s5_sci" / "chunk00" / "*.epf"))).read_text().splitlines()
    period = next(float(line.split()[1]) for line in lines if line.startswith("per "))
    if any(line.startswith("step") for line in lines):
        raise ValueError(f"{planet} {det}: the production fit holds a step, which this recipe does not model")
    orbit = {"t0": fitted["t0_bmjd"], "per": period, "a": fitted["a_rs"], "inc": fitted["inc"], "rp": fitted["rp"]}

    time = spec.time.values.astype(np.float64)
    wave = spec.wave_1d.values.astype(np.float64)
    flux = spec.optspec.values.astype(np.float64)
    masked = spec.optmask.values.astype(bool) | np.logical_not(np.isfinite(flux))
    lo, hi, limb = lc.wave_low.values, lc.wave_hi.values, lc["exotic-ld_quad"].values
    production = np.ma.masked_where(lc.mask.values.astype(bool), lc.data.values)
    if not np.array_equal(lc.time.values.astype(np.float64), time):
        raise ValueError("the light curves and the spectra have different times")

    direct_jobs, native_jobs, direct_common, native_common, owner, worst = [], [], [], [], [], 0.0
    for b in range(lo.size):
        cols = [c for c in np.flatnonzero((wave >= lo[b]) & (wave < hi[b])) if not masked[:, c].all()]
        mean = np.ma.mean(np.ma.masked_where(masked[:, cols], flux[:, cols]), axis=1)
        mean_mask = clip(mean.filled(np.nan), np.ma.getmaskarray(mean).copy())
        rebuilt = np.ma.masked_where(mean_mask, mean.filled(np.nan))
        if np.any(mean_mask != np.ma.getmaskarray(production[b])):
            raise ValueError(f"bin {b}: the rebuilt light curve masks other integrations than the production one")
        worst = max(worst, float(np.ma.max(np.abs(rebuilt / production[b] - 1.0))))
        col_masks = [clip(flux[:, c], masked[:, c].copy()) for c in cols]
        union = mean_mask | np.any(col_masks, axis=0)
        direct_jobs.append((time, mean.filled(np.nan), mean_mask, orbit, limb[b]))
        direct_common.append((time, mean.filled(np.nan), union, orbit, limb[b]))
        for c, col_mask in zip(cols, col_masks):
            native_jobs.append((time, flux[:, c], col_mask, orbit, limb[b]))
            native_common.append((time, flux[:, c], union, orbit, limb[b]))
            owner.append(b)
    if worst > REBUILD_TOLERANCE:
        raise ValueError(f"the rebuilt direct light curves differ from production by {worst:.1e}")
    print(f"{planet} {det}: {lo.size} bins, {len(native_jobs)} fitted columns of {wave.size}")
    print(f"rebuilt direct light curves against production: largest relative difference {worst:.1e}, masks equal")

    with Pool(nproc) as pool:
        direct, direct_c = (np.array(pool.map(fit, jobs)) for jobs in (direct_jobs, direct_common))
        native, native_c = (np.array(pool.map(fit, jobs, chunksize=8)) for jobs in (native_jobs, native_common))
    owner_of = np.array(owner)
    rows = []
    for b in range(lo.size):
        d, e, level = native[owner_of == b].T
        dc, _, level_c = native_c[owner_of == b].T
        w = 1.0 / e**2
        rows.append(
            {
                "wave_low": lo[b],
                "wave_hig": hi[b],
                "columns": d.size,
                "direct_ppm": PPM * direct[b, 0],
                "direct_err_ppm": PPM * direct[b, 1],
                "native_ivar_ppm": PPM * np.sum(w * d) / np.sum(w),
                "native_ivar_err_ppm": PPM / np.sqrt(np.sum(w)),
                "native_flux_ppm": PPM * np.sum(level * d) / np.sum(level),
                "common_direct_ppm": PPM * direct_c[b, 0],
                "common_native_flux_ppm": PPM * np.sum(level_c * dc) / np.sum(level_c),
                "column_scatter_over_error": float(np.std((d - np.sum(w * d) / np.sum(w)) / e, ddof=1)),
            }
        )
    table = pd.DataFrame(rows)
    table.to_csv(out_csv, index=False, float_format="%.9g")

    mid = 0.5 * (table.wave_low + table.wave_hig).to_numpy()
    err = table.direct_err_ppm.to_numpy()
    for name, base in (
        ("native_ivar_ppm", "direct_ppm"),
        ("native_flux_ppm", "direct_ppm"),
        ("common_native_flux_ppm", "common_direct_ppm"),
    ):
        diff = (table[name] - table[base]).to_numpy()
        mean, mean_err, slope, slope_err = trend(mid, diff)
        print(
            f"{name} minus {base}: mean {mean:+.2f} +- {mean_err:.2f} ppm, slope {slope:+.2f} +- {slope_err:.2f} "
            f"ppm/um, rms {rms(diff):.2f} ppm = {rms(diff / err):.3f} of a bin error, "
            f"largest {np.max(np.abs(diff / err)):.3f}"
        )
    ratio = (table.native_ivar_err_ppm / table.direct_err_ppm).to_numpy()
    print(
        f"binned native error over direct error: median {np.median(ratio):.3f}, {ratio.min():.3f} to {ratio.max():.3f}"
    )
    print(f"column depths in a bin, scatter over their errors: median {table.column_scatter_over_error.median():.3f}")
    published = pd.read_csv(one(str(top / "spectrum" / f"*{det.upper()}_R100.csv")))
    if not np.allclose(published.wave_low, lo) or not np.allclose(published.wave_hig, hi):
        raise ValueError("the production spectrum is on other bins than the light curves")
    rp = published["rp/rs"].to_numpy()
    emcee, emcee_err = PPM * rp**2, PPM * rp * (published["rp/rs_err_low"] + published["rp/rs_err_hih"]).to_numpy()
    diff = table.direct_ppm.to_numpy() - emcee
    print(
        f"direct least squares minus the production emcee spectrum: mean {diff.mean():+.2f} ppm, rms "
        f"{rms(diff):.2f} ppm = {rms(diff / emcee_err):.3f} of a bin error; least-squares error over emcee "
        f"error: median {np.median(err / emcee_err):.3f}"
    )


if __name__ == "__main__":
    main()
