"""Write the science spectra with the errors a light-curve fit cannot see: NIRCam columns, the MIRI sky and MIRI counts.

usage: extra_errors.py TARGET

Reads TARGET/spectrum/<mode>_<DET>_R100.csv (written by compare.py) and writes <mode>_<DET>_R100_total_err.csv beside
it: the same bins and depths, with the extra error of each bin added in quadrature. For MIRI it also writes
<mode>_<DET>_R100_shared_err.csv, the two errors that all bins of a visit share. The spec builder reads both
(extensive_methods.md "Errors added to the fit's").
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from astropy.io import fits
from miri_sky import SKY_EXCESS_FILE
from numpy.typing import NDArray
from reduce import detectors, in_published_mask, load_settings, newest_dir, stage3_columns, stage3_record, topdir_of

FloatArray = NDArray[np.float64]

PPM = 1e6
SECONDS_PER_DAY = 86400.0
NIRCAM_MODES = ("F322W2", "F444W")
# Scatter of the depth from one detector column to the next beyond its noise, over the depth: 0.38-0.40 % on four
# NIRCam spectra (notes.md "NIRCam depth errors of single detector columns"). It averages down over a bin's columns.
NIRCAM_COLUMN_SCATTER = 0.0039
# Fractional error of the MIRI sky correction's size, common to every bin (notes.md "MIRI sky light under the trace").
MIRI_SKY_SCALE_ERROR = 0.15
MIRI_APERTURE_HW = 5  # spec_hw of templates/miri/S3.ecf
# The next constants: notes.md "MIRI counts that depend on brightness".
FASTR1_FRAME_S = 0.15904  # time of one reading of the slitless subarray, s
SLITLESS_FIRST_ROW = 528  # of the slitless subarray on the full detector, from 0
RAMP_WEIGHT_POWER = 10  # stcal's ramp fit weights a reading by |reading - middle|^10 at signal-to-noise above 100
# Extra counts of reading step j = 2, 3, ... after a reset, in the 11 columns of a row: ln E = a2 x^2 + a1 x + a0, E in
# DN, x = ln(D / AFTER_RESET_CHARGE), D the charge the row held when the integration before ended. Later steps have none.
AFTER_RESET_CHARGE = 5e4  # DN
AFTER_RESET_CURVES = np.array(
    [
        [-0.115, 0.680, 5.057],
        [-0.124, 0.661, 4.602],
        [-0.169, 0.619, 4.197],
        [-0.223, 0.556, 3.827],
        [-0.258, 0.474, 3.437],
        [-0.391, 0.409, 3.092],
        [-0.337, 0.284, 2.667],
        [-0.415, 0.167, 2.328],
        [-0.481, -0.037, 2.044],
    ]
)
AFTER_RESET_LOWEST_CHARGE = 3e3  # DN, the faintest rows the curves were measured on
COUNT_RATE_LOSS = 6.5e-7  # fraction of the counts lost per DN per reading in a row, from calibration stars
ERROR_COLUMNS = ["rp/rs_err_low", "rp/rs_err_hih"]
SHARED_COLUMNS = ["rp/rs_after_reset", "rp/rs_count_rate"]


def nircam_error(depth: FloatArray, n_columns: NDArray[np.int_]) -> FloatArray:
    """Return the depth error of each bin [nbin] from the scatter between its detector columns."""
    return NIRCAM_COLUMN_SCATTER * depth / np.sqrt(n_columns)


def miri_error(depth: FloatArray, in_bin: NDArray[np.bool_], spec: dict[str, FloatArray], maps: dict) -> FloatArray:
    """Return the depth error of each bin from the sky correction.

    A leftover R of sky under a star of flux F changes a depth d by d R / F. Its error is the scatter of the
    blank skies' R about their fit, plus MIRI_SKY_SCALE_ERROR of the correction itself, in quadrature.

    Parameters
    ----------
    depth : ndarray [nbin]
        Transit depths.
    in_bin : ndarray of bool [nbin, nrow]
        The detector rows of each bin.
    spec : dict
        Of the Stage 3 spectrum: `medflux` [ncol, nrow], and the medians over time of `optspec` and `skylev` [nrow],
        in electrons, and `source`, the column index of the trace.
    maps : dict
        `departures` [nblank, ncol, nrow] and `correction` [ncol, nrow] of `miri_sky.SkyExcess`.

    Returns
    -------
    ndarray [nbin]
        Depth errors.
    """
    near = np.abs(np.arange(spec["medflux"].shape[0]) - spec["source"]) <= MIRI_APERTURE_HW
    profile = np.where(near[:, None], np.clip(np.nan_to_num(spec["medflux"]), 0.0, None), 0.0)
    profile /= profile.sum(axis=0)
    # Horne's weights, as Eureka!'s optimal extraction applies them; the read noise is small beside the photons
    weight = profile / (profile * spec["optspec"] + spec["skylev"])
    weight /= (weight * profile).sum(axis=0)
    left = np.einsum("cr,ncr->nr", weight, maps["departures"]) * spec["skylev"]
    removed = (weight * maps["correction"]).sum(axis=0) * spec["skylev"]
    star = in_bin @ spec["optspec"]
    scatter = np.sqrt(np.sum((left @ in_bin.T / star) ** 2, axis=0))
    return depth * np.hypot(scatter, MIRI_SKY_SCALE_ERROR * (in_bin @ removed) / star)


def miri_shared_errors(depth: FloatArray, rate: FloatArray, n_groups: int) -> FloatArray:
    """Return the size of the two depth errors that all bins of a MIRI visit share.

    A star that dims by a depth d changes the measured rate R by d R only if counts follow light. Two effects break it.
    Counts left over from the integration before add E_j(D) to step j of a ramp, which changes the depth by
    -d sum(c_j E_j (1 - dlnE_j/dlnD)) / R, with c_j the weight of the step in the fitted slope; and a bright row loses a
    fraction k R of its counts, which changes it by -d k R.
    Neither is corrected: each is used at its full size as one error that moves every bin of the visit together.

    Parameters
    ----------
    depth : ndarray [nbin]
        Transit depths.
    rate : ndarray [nbin]
        Star's counts in one detector row, DN per reading, the mean over each bin's rows.
    n_groups : int
        Readings in one integration; the first and the last are not used in the slope.

    Returns
    -------
    ndarray [2, nbin]
        Depth errors after the reset and with the count rate; the bins of one row change by these amounts together.
    """
    reading = np.arange(n_groups - 2) - (n_groups - 3) / 2  # of the slope, from the middle one
    slope = np.abs(reading) ** RAMP_WEIGHT_POWER * reading
    step_weights = np.cumsum(slope[::-1])[::-1][1:] / (slope @ reading)  # step j raises every later reading
    curves = AFTER_RESET_CURVES[: step_weights.size]
    x = np.log(np.maximum(rate * (n_groups - 2), AFTER_RESET_LOWEST_CHARGE) / AFTER_RESET_CHARGE)
    a2, a1, a0 = curves.T[:, :, None]
    left_over = np.exp(a2 * x**2 + a1 * x + a0)
    after_reset = step_weights[: len(curves)] @ (left_over * (1 - (2 * a2 * x + a1))) / rate
    return depth * np.stack([after_reset, COUNT_RATE_LOSS * rate])


def read_count_rate(folder: Path, in_bin: NDArray[np.bool_]) -> tuple[FloatArray, int]:
    """Return the star's DN per reading per row in each bin and the readings per integration of a MIRI visit."""
    with h5py.File(next(folder.glob("S3_*_SpecData.h5")), "r") as f:
        electrons = np.nanmedian(f["optspec"][:], axis=0)
        cadence = float(np.median(np.diff(f["time"][:]))) * SECONDS_PER_DAY
        rows, trace = f["x"][:], round(float(np.nanmedian(f["centroid_y"][:])))
        column = f["y"][trace]
        gain = fits.getdata(f.attrs["gainfile"])[SLITLESS_FIRST_ROW + rows, column]
    n_frames = round(cadence / FASTR1_FRAME_S)  # the readings and one reset; Stage 3 multiplies the rate by this time
    return in_bin @ (electrons / gain) / in_bin.sum(axis=1) / n_frames, n_frames - 1


def read_miri_spectrum(folder: Path) -> tuple[dict, dict]:
    """Return the `spec` and `maps` of `miri_error` from the Stage 3 aperture folder."""
    with h5py.File(next(folder.glob("S3_*_SpecData.h5")), "r") as f:
        spec = {
            "medflux": f["medflux"][:],
            "optspec": np.nanmedian(f["optspec"][:], axis=0),
            "skylev": np.nanmedian(f["skylev"][:], axis=0),
            "source": round(float(np.nanmedian(f["centroid_y"][:]))),
        }
    with np.load(folder / SKY_EXCESS_FILE) as f:
        return spec, {k: f[k] for k in ("departures", "correction")}


def write_total_error(target: str, det: str) -> pd.DataFrame | None:
    """Write one detector's spectrum with its extra error; return bin centres, fit and extra depth errors (ppm)."""
    s = load_settings(target, det)
    if s["mode"] not in (*NIRCAM_MODES, "MIRI_LRS"):
        return None
    topdir = topdir_of(target)
    path = topdir / "spectrum" / f"{s['mode']}_{det.upper()}_R100.csv"
    table = pd.read_csv(path, index_col=0, float_precision="round_trip")
    stage3 = newest_dir(topdir, det, "Stage3", s["stage3_revision"])
    x, wave = stage3_columns(topdir, stage3, det)
    used = np.logical_not(
        np.isin(x, stage3_record(str(topdir / stage3))["masked_columns"]) | in_published_mask(s, wave)
    )
    # bin membership at Eureka!'s precision, as reduce.py write_bins
    lo, hi = (table[k].to_numpy(np.float32)[:, None] for k in ("wave_low", "wave_hig"))
    in_bin = used & (wave.astype(np.float32) >= lo) & (wave.astype(np.float32) < hi)
    if not in_bin.any(axis=1).all():
        raise ValueError(f"{path}: a bin holds no detector column of {stage3}: the spectrum is of another Stage 3 run")
    rp = table["rp/rs"].to_numpy(np.float64)
    shared = np.empty((0, rp.size))
    if s["mode"] in NIRCAM_MODES:
        extra = nircam_error(rp**2, in_bin.sum(axis=1))
    else:
        folder = Path(glob.glob(str(topdir / stage3 / "*" / "S3_*_SpecData.h5"))[0]).parent
        shared = miri_shared_errors(rp**2, *read_count_rate(folder, in_bin))
        extra = np.sqrt(miri_error(rp**2, in_bin, *read_miri_spectrum(folder)) ** 2 + np.sum(shared**2, axis=0))
    fit = 2 * rp * table[ERROR_COLUMNS].mean(axis=1)
    for k in ERROR_COLUMNS:
        table[k] = np.hypot(table[k], extra / (2 * rp))
    table.to_csv(path.with_name(f"{path.stem}_total_err.csv"))
    if len(shared):  # beside the total errors they are part of, which the spec builder checks
        columns = dict(zip(SHARED_COLUMNS, shared / (2 * rp), strict=True))
        table.assign(**columns).to_csv(path.with_name(f"{path.stem}_shared_err.csv"))
    return pd.DataFrame({"wave": table["wave"], "fit_ppm": fit * PPM, "extra_ppm": extra * PPM})


def main() -> None:
    """Write the total-error spectrum of every NIRCam or MIRI detector of the target on the command line."""
    target = sys.argv[1]
    for det in detectors(target):
        errors = write_total_error(target, det)
        if errors is not None:
            print(
                f"{target} {det}: median error {errors.fit_ppm.median():.1f} ppm from the fit, "
                f"{errors.extra_ppm.median():.1f} ppm added\n{errors.round(1).to_string(index=False)}"
            )


if __name__ == "__main__":
    main()
