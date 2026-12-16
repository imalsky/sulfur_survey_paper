"""Rough transit depth of named detector columns in the driver and base Stage 3 spectra, with their flux ratio.

usage: driver_column_depths.py DRIVER_TARGET_DIR BASE_RUN_DIR DET COLUMN [COLUMN ...]
"""

import pathlib, sys, h5py, numpy as np


def spectra(folder, pattern):
    """Return column index, optimal spectrum and time of the newest Stage 3 file under folder matching pattern."""
    files = sorted(folder.glob(pattern), key=lambda p: p.stat().st_mtime)
    with h5py.File(files[-1]) as f:
        return np.asarray(f["x"]), np.asarray(f["optspec"], float), np.asarray(f["time"], float)


d, b, det = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3]
cols = [int(c) for c in sys.argv[4:]]
xd, sd, t = spectra(d / det / "Stage3", "S3_*/ap*/*SpecData.h5")
xb, sb, _ = spectra(b / det / "Stage3_both", "S3_*/ap*/*SpecData.h5")
white = np.nansum(sd, axis=1)
white /= np.median(white)
inn = white < np.percentile(white, 30)
out = white > np.percentile(white, 60)  # rough: deepest 30 % against the top 40 %


def depth(s):
    """Return the rough depth in ppm of each column: the deepest 30 % of the white light against the top 40 %."""
    return (1 - np.nanmean(s[inn], axis=0) / np.nanmean(s[out], axis=0)) * 1e6


dd, db = depth(sd), depth(sb)
for c in cols:
    i, j = int(np.flatnonzero(xd == c)[0]), int(np.flatnonzero(xb == c)[0])
    nb = np.r_[dd[i - 12 : i - 2], dd[i + 3 : i + 13]]
    print(
        f"{det} column {c}: depth driver {dd[i]:.0f}, base {db[j]:.0f} ppm; "
        f"neighbours (driver) {np.median(nb):.0f} +- {nb.std():.0f}; "
        f"flux driver/base {np.nanmedian(sd[:, i] / sb[:, j]):.4f}"
    )
