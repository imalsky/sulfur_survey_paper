"""Level of one instrument against another where their adopted spectra overlap, with the noise their bins share.

usage: python level_between_instruments.py > level_between_instruments.log   (from this folder, workspace python)
"""

from pathlib import Path

import numpy as np
import pandas as pd

SPECTRA = Path(__file__).resolve().parents[4] / "data" / "inhouse_reductions"
STEP = 0.02  # width of the common bins, in ln(wavelength)
PAIRS = [
    ("WASP-39b/G395H_NRS1", "WASP-39b_F322W2/F322W2_NRCALONG"),
    ("WASP-107b_G395H/G395H_NRS1", "WASP-107b_F322W2/F322W2_NRCALONG"),
    ("WASP-107b_G395H/G395H_NRS2", "WASP-107b_F444W/F444W_NRCALONG"),
    ("WASP-39b_SOSS/SOSS_ORDER1", "WASP-39b_F322W2/F322W2_NRCALONG"),
    ("WASP-107b_SOSS/SOSS_ORDER1", "WASP-107b_F322W2/F322W2_NRCALONG"),
]


def spectrum(name):
    """Wavelength edges, depth (ppm) and covariance of one adopted spectrum."""
    visit, stem = name.split("/")
    folder = SPECTRA / visit / "spectrum"
    path = folder / f"{stem}_R100_total_err.csv"
    table = pd.read_csv(path if path.exists() else folder / f"{stem}_R100.csv")
    ratio = table["rp/rs"].to_numpy()
    error = 2 * ratio * (table["rp/rs_err_low"] + table["rp/rs_err_hih"]).to_numpy() / 2 * 1e6
    correlation = pd.read_csv(folder / f"{stem}_R100_correlation.csv").filter(regex=r"^r\d+$").to_numpy()
    if correlation.shape != (len(table), len(table)):
        raise ValueError(f"{name}: correlation {correlation.shape} for {len(table)} bins")
    edges = table[["wave_low", "wave_hig"]].to_numpy()
    return edges, ratio**2 * 1e6, correlation * np.outer(error, error)


def rebin(edges, depth, covariance, grid):
    """Overlap-weighted means on the common grid, and their covariance."""
    low = np.maximum(edges[:, 0], grid[:-1, None])
    high = np.minimum(edges[:, 1], grid[1:, None])
    weight = np.clip(high - low, 0, None)
    weight /= weight.sum(1, keepdims=True)
    return weight @ depth, weight @ covariance @ weight.T


for first, second in PAIRS:
    a, b = spectrum(first), spectrum(second)
    start, stop = max(a[0].min(), b[0].min()), min(a[0].max(), b[0].max())
    grid = np.exp(np.linspace(np.log(start), np.log(stop), max(2, round(np.log(stop / start) / STEP)) + 1))
    depth_a, cov_a = rebin(*a, grid)
    depth_b, cov_b = rebin(*b, grid)
    precision = np.linalg.inv(cov_a + cov_b)
    difference = depth_a - depth_b
    offset = precision.sum(0) @ difference / precision.sum()
    residual = difference - offset
    level = depth_b.mean()
    print(
        f"{first} minus {second}, {start:.2f}-{stop:.2f} um: {offset:+.0f} +- {precision.sum() ** -0.5:.0f} ppm"
        f" = {offset / level * 100:+.2f} +- {precision.sum() ** -0.5 / level * 100:.2f} % of the depth;"
        f" plain mean {difference.mean():+.0f};"
        f" chi-square {residual @ precision @ residual:.1f} for {len(difference) - 1}"
    )
