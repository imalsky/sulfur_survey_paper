"""Measure how far the wavelength bins of a detector share noise, from the residuals of their light-curve fits.

usage: shared_noise.py TARGET

Reads the table Stage 5 saves for each science bin (time, data, model, residuals) and writes, beside the spectrum of
compare.py, TARGET/spectrum/<mode>_<DET>_R100_correlation.csv: that spectrum and the correlation matrix of its bins'
errors, after Holmberg & Madhusudhan (2023, MNRAS 524, 377, section 6.3). The spec builder turns it into the error
matrix of the fit (extensive_methods.md "Noise shared between wavelength bins").
"""

import re
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd
from astropy.io import ascii as ascii_table
from numpy.typing import NDArray
from reduce import detectors, load_settings, topdir_of
from scipy.optimize import nnls

FloatArray = NDArray[np.float64]

# Decay lengths tried, in bins: from one bin to about the whole of a detector's band (30 bins on most of them).
DECAY_BINS = (1, 2, 4, 8, 16, 32)
WAVE_TOL_UM = 1e-6  # how far a fit's bin centre may sit from the spectrum's: the same number, printed twice
DECIMALS = 6


class SharedNoise(NamedTuple):
    """The smoothed correlation of a detector's bins: ``shared`` + ``local`` exp(-|i - j| / ``decay_bins``)."""

    matrix: FloatArray  # [nbin, nbin], 1 on the diagonal
    shared: float
    local: float
    decay_bins: int


def residual_correlation(residuals: FloatArray) -> FloatArray:
    """Return the correlation [nbin, nbin] of the bins' residuals [nbin, ntime]; NaN marks a clipped point.

    A pair of bins is averaged over the times both keep. The residuals are of a fit with a free baseline, so no mean is
    taken off.
    """
    kept = np.isfinite(residuals)
    r = np.where(kept, residuals, 0.0)
    pairs = kept.astype(np.float64) @ kept.T.astype(np.float64)
    if pairs.min() < 1:
        raise ValueError("two bins share no kept point, so their residuals have no correlation")
    cov = (r @ r.T) / pairs
    sd = np.sqrt(np.diag(cov))
    return cov / np.outer(sd, sd)


def smooth(correlation: FloatArray) -> SharedNoise:
    """Fit a constant plus an exponential in bin distance to a correlation matrix, both at least 0.

    The measured matrix carries the sampling noise of one visit, which would move the fit's results (notes.md "Error
    matrix from the light-curve residuals"). Least squares over all pairs of bins; the decay length is the best of
    `DECAY_BINS`.
    """
    n = len(correlation)
    distance = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    pair = np.triu_indices(n, 1)
    fits = []
    for length in DECAY_BINS:
        terms = np.stack([np.ones(len(pair[0])), np.exp(-distance[pair] / length)], axis=1)
        (shared, local), misfit = nnls(terms, correlation[pair])
        fits.append((misfit, length, shared, local))
    _, length, shared, local = min(fits)
    matrix = shared + local * np.exp(-distance / length)
    np.fill_diagonal(matrix, 1.0)
    return SharedNoise(matrix, float(shared), float(local), length)


def read_residuals(topdir: Path, det: str, wave: FloatArray) -> FloatArray:
    """Return the residuals [nbin, ntime] of the science fits of the bins centred on `wave` (um).

    On MIRI the Gaussian process is part of the model, so they hold no slow noise; its error is in each bin's own
    error, which the matrix leaves as it is.
    """
    files = {}
    for f in (topdir / det / "Stage5_sci").glob("chunk*/S5_*/*/S5_*_Table_Save_ch*.txt"):
        channel = int(re.search(r"_ch(\d+)\.txt$", f.name).group(1))
        if channel in files:
            raise RuntimeError(f"two fits of channel {channel}: {files[channel]} and {f}")
        files[channel] = f
    if sorted(files) != list(range(len(wave))):
        raise RuntimeError(f"{topdir / det}: fits of channels {sorted(files)} for a spectrum of {len(wave)} bins")
    rows = []
    for k, centre in enumerate(wave):
        table = ascii_table.read(files[k], format="ecsv")
        fitted = float(np.nanmedian(np.asarray(table["wavelength"], np.float64)))
        if abs(fitted - centre) > WAVE_TOL_UM:
            raise RuntimeError(f"{files[k]}: its bin is centred on {fitted} um, the spectrum's bin {k} on {centre} um")
        rows.append(np.ma.filled(np.ma.asarray(table["residuals"], np.float64), np.nan))
    if len({len(r) for r in rows}) != 1:
        raise RuntimeError(f"{topdir / det}: the bins' fits differ in length, so their times do not match")
    return np.array(rows)


def write_correlation(target: str, det: str) -> SharedNoise:
    """Write the correlation of one detector's bins beside its spectrum and return it."""
    topdir = topdir_of(target)
    path = topdir / "spectrum" / f"{load_settings(target, det)['mode']}_{det.upper()}_R100.csv"
    bins = pd.read_csv(path, index_col=0, float_precision="round_trip")
    noise = smooth(residual_correlation(read_residuals(topdir, det, bins["wave"].to_numpy())))
    matrix = pd.DataFrame(noise.matrix.round(DECIMALS), index=bins.index, columns=[f"r{k}" for k in range(len(bins))])
    pd.concat([bins, matrix], axis=1).to_csv(path.with_name(f"{path.stem}_correlation.csv"))
    return noise


def main() -> None:
    """Write the correlation of every detector of the target on the command line."""
    target = sys.argv[1]
    for det in detectors(target):
        n = write_correlation(target, det)
        print(
            f"{target} {det}: {len(n.matrix)} bins, correlation {n.shared:.3f} at any distance plus {n.local:.3f} "
            f"decaying over {n.decay_bins} bins"
        )


if __name__ == "__main__":
    main()
