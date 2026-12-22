"""Write the science spectra with the errors a light-curve fit cannot see: NIRCam columns and the MIRI sky.

usage: extra_errors.py TARGET

Reads TARGET/spectrum/<mode>_<DET>_R100.csv (written by compare.py) and writes <mode>_<DET>_R100_total_err.csv beside
it: the same bins and depths, with the extra error of each bin added in quadrature. The spec builder reads that file for
NIRCam and MIRI (extensive_methods.md "Errors added to the fit's").
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from miri_sky import SKY_EXCESS_FILE
from numpy.typing import NDArray
from reduce import detectors, in_published_mask, load_settings, newest_dir, stage3_columns, stage3_record, topdir_of

FloatArray = NDArray[np.float64]

PPM = 1e6
NIRCAM_MODES = ("F322W2", "F444W")
# Scatter of the depth from one detector column to the next beyond its noise, over the depth: 0.38-0.40 % on four
# NIRCam spectra (notes.md "NIRCam depth errors of single detector columns"). It averages down over a bin's columns.
NIRCAM_COLUMN_SCATTER = 0.0039
# Fractional error of the MIRI sky correction's size, common to every bin (notes.md "MIRI sky light under the trace").
MIRI_SKY_SCALE_ERROR = 0.15
MIRI_APERTURE_HW = 5  # spec_hw of templates/miri/S3.ecf
ERROR_COLUMNS = ["rp/rs_err_low", "rp/rs_err_hih"]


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
    if s["mode"] in NIRCAM_MODES:
        extra = nircam_error(rp**2, in_bin.sum(axis=1))
    else:
        folder = Path(glob.glob(str(topdir / stage3 / "*" / "S3_*_SpecData.h5"))[0]).parent
        extra = miri_error(rp**2, in_bin, *read_miri_spectrum(folder))
    fit = 2 * rp * table[ERROR_COLUMNS].mean(axis=1)
    for k in ERROR_COLUMNS:
        table[k] = np.hypot(table[k], extra / (2 * rp))
    table.to_csv(path.with_name(f"{path.stem}_total_err.csv"))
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
