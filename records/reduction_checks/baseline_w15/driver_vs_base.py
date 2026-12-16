"""Compare the Stage 3 spectra of WASP-15b from the survey driver with those of the setting-steps base.

usage: driver_vs_base.py DRIVER_TARGET_DIR BASE_RUN_DIR
Both hold DET/Stage3*/S3_*/ap*/..._SpecData.h5. The base is the published recipe with the decided departures
(setting_steps.sh). Per detector, on the columns both extract: the largest and median relative difference of the
optimal spectra, the share of masked elements that differ, and the scatter of the ratio of the white light curves.
"""

import pathlib
import sys

import h5py
import numpy as np

PPM = 1e6


def spectra(folder: pathlib.Path, pattern: str):
    """Return column index, optimal spectrum and optimal mask of the newest Stage 3 file matching pattern."""
    files = sorted(folder.glob(pattern), key=lambda p: p.stat().st_mtime)
    with h5py.File(files[-1]) as f:
        return np.asarray(f["x"]), np.asarray(f["optspec"], float), np.asarray(f["optmask"]).astype(bool)


driver, base = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
for det in ("nrs1", "nrs2"):
    x_d, s_d, m_d = spectra(driver / det / "Stage3", "S3_*/ap*/*SpecData.h5")
    x_b, s_b, m_b = spectra(base / det / "Stage3_both", "S3_*/ap*/*SpecData.h5")
    both, i_d, i_b = np.intersect1d(x_d, x_b, return_indices=True)
    s_d, m_d, s_b, m_b = s_d[:, i_d], m_d[:, i_d], s_b[:, i_b], m_b[:, i_b]
    good = np.logical_not(m_d | m_b) & np.isfinite(s_d) & np.isfinite(s_b) & (s_b > 0)
    rel = np.where(good, s_d / np.where(good, s_b, 1.0) - 1.0, np.nan)
    white_d, white_b = np.nansum(np.where(good, s_d, 0.0), axis=1), np.nansum(np.where(good, s_b, 0.0), axis=1)
    ratio = white_d / white_b
    column = np.nanmedian(rel, axis=0)
    worst = int(np.nanargmax(np.abs(column)))
    print(
        f"{det}: columns {both[0]}-{both[-1]} ({both.size}); integrations {s_d.shape[0]} and {s_b.shape[0]}; "
        f"relative difference: largest {np.nanmax(np.abs(rel)):.2e}, median abs {np.nanmedian(np.abs(rel)):.2e}; "
        f"mask differs in {np.mean(m_d != m_b):.2e} of the elements; "
        f"white light curve ratio: mean - 1 {(ratio.mean() - 1) * PPM:+.1f} ppm, scatter {ratio.std() * PPM:.1f} ppm; "
        f"largest column median {column[worst]:+.2e} at column {both[worst]}"
    )
