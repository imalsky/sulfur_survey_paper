"""Run Eureka!'s unbinned Stage 4 clip (same code in the paper's version and in 1.4) under this Python's astropy.

usage: clip_versions.py RUN DET ARM SIGMA BOX_WIDTH MAXITERS
Prints the number of clipped points per segment and how far the binned light curves are from the published ones.
"""

import pathlib
import sys

import astropy
import h5py
import numpy as np
from astropy.convolution import Box1DKernel, convolve
from astropy.stats import sigma_clip

run, det, arm = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
sigma, box_width, maxiters = float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
PUB = (
    pathlib.Path(__file__).resolve().parents[3]
    / "records"
    / "published_spectra"
    / "raw"
    / "zenodo_14779026"
    / "light_curves_and_models"
    / "Eureka_r1"
)
SEGMENTS = ((0, 260), (260, 520), (520, 685))


def clip_outliers(data, mask):
    """The body of eureka.lib.clipping.clip_outliers with boundary 'fill' and fill_value 'mask'."""
    data = np.ma.masked_invalid(np.ma.copy(data))
    data = np.ma.masked_where(mask, data)
    kernel = Box1DKernel(box_width)
    outliers = np.zeros_like(data, dtype=bool)
    new_clipped, i = True, 0
    while i < maxiters and new_clipped:
        i += 1
        bound_val = np.ma.median(data)
        smoothed_data = convolve(data, kernel, boundary="fill", fill_value=bound_val)
        residuals = data - smoothed_data
        residuals = sigma_clip(residuals, sigma=sigma, maxiters=maxiters, cenfunc=np.ma.median)
        new_outliers = np.ma.getmaskarray(residuals)
        if np.all(new_outliers == outliers):
            new_clipped = False
        else:
            outliers = new_outliers
            data = np.ma.masked_where(outliers, data)
    return outliers


f = sorted((run / det / f"Stage3_{arm}").glob("S3_*/ap*/*SpecData.h5"), key=lambda p: p.stat().st_mtime)[-1]
with h5py.File(f, "r") as ds:
    wave, opt, mask = ds["wave_1d"][:], ds["optspec"][:].astype(float), ds["optmask"][:].astype(bool)
clipped = np.zeros_like(mask)
for w in range(opt.shape[1]):
    clipped[:, w] = clip_outliers(opt[:, w], mask[:, w])
print(
    f"astropy {astropy.__version__}, numpy {np.__version__}: clipped points per segment",
    [int(clipped[a:b].sum()) for a, b in SEGMENTS],
    "of",
    [int((b - a) * opt.shape[1]) for a, b in SEGMENTS],
)
SPECTRA = pathlib.Path(__file__).resolve().parents[1] / "published" / "transmission_spectra" / "Eureka_r1"
TABLE = {
    "R100": "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    "R400": "WASP-15b_Eureka_transmsission_spectrum_R400_17July24.dat",
}
for grid in ("R100", "R400"):
    with h5py.File(PUB / f"Eureka_WASP-15_{grid}_lightcurves.h5", "r") as pub:
        fp, centre = pub[f"{det.upper()}_light_curves"][:], pub[f"{det.upper()}_wavelengths(micron)"][:]
    fp[fp <= 0] = np.nan
    table_centre, half = np.loadtxt(SPECTRA / TABLE[grid], usecols=(0, 1), unpack=True)
    half = half[[int(np.argmin(np.abs(table_centre - c))) for c in centre]]
    lo, hi = centre - half, centre + half
    for name, bad in (("plain mean ", mask), ("clipped mean", mask | clipped)):
        kept, rows = np.ma.masked_array(opt, bad), []
        for i in range(lo.size):
            cols = np.flatnonzero((wave >= lo[i]) & (wave < hi[i]))
            if cols.size == 0:
                continue
            lc = np.ma.mean(kept[:, cols], axis=1).filled(np.nan)
            a, p = lc / np.nanmedian(lc), fp[i] / np.nanmedian(fp[i])
            rows.append([np.nanstd(a[s0:s1] - p[s0:s1]) * 1e6 for s0, s1 in SEGMENTS])
        print(
            f"  {grid} {name}: median over {len(rows)} bins of rms(ours - published), ppm, per segment:",
            np.round(np.median(np.array(rows), axis=0), 0),
        )
