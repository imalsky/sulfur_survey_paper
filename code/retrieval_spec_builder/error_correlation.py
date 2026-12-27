"""The correlation of a case's bin errors, from the matrices of the driver's shared_noise.py.

Bins i and j of one detector or order have the error covariance R_ij s_i s_j, with s the light-curve errors and R the
driver's matrix. Of the errors that extra_errors.py adds, those of its shared file, e, move all bins of a MIRI visit
together and the others are each bin's own, so the correlation of the total errors S is (R_ij s_i s_j + e_i e_j) /
(S_i S_j) off the diagonal, summed over the e. Two detectors, orders or visits share nothing (extensive_methods.md
"Noise shared between wavelength bins").
"""

import io
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from planets import SHARED_ERROR, Source, fit_suffix

FloatArray = NDArray[np.float64]
# group, centre, lower edge, upper edge, depth error, correlation
Block = tuple[str, FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]

FILE_NAME = "bin_correlation.npz"  # in the case's folder, `obs_correlation` of its spec


class NoMatrixError(Exception):
    """A spectrum without the matrix that belongs to it; the message says what to run."""


def product_correlation(src: Source, reduced: Path, n_bins: int) -> FloatArray:
    """Return the correlation of the errors of one product's bins, by wavelength and before any cut.

    The driver's matrix file repeats the columns of its spectrum, which shows that the two belong together.

    Parameters
    ----------
    src : tuple
        The product's source entry of `planets.PLANETS`. The bins of a published spectrum count as independent.
    reduced : Path
        The folder of the in-house reductions.
    n_bins : int
        The number of bins of the product.

    Returns
    -------
    ndarray [nbin, nbin]
        The correlation, 1 on the diagonal.

    Raises
    ------
    NoMatrixError
        The matrix or a MIRI visit's shared errors are missing, or belong to another version of the spectrum.
    """
    if src[0] != "inhouse":
        return np.eye(n_bins)
    target, stem = src[1].split("/")
    spectrum, total, path = (
        reduced / target / "spectrum" / f"{stem}_R100{ending}.csv" for ending in ("", fit_suffix(stem), "_correlation")
    )
    if not path.exists():
        raise NoMatrixError(f"{path} is missing: run the driver's shared_noise.py for {target}")
    ours, fitted, table = (np.loadtxt(p, delimiter=",", skiprows=1, ndmin=2) for p in (spectrum, total, path))
    n, columns = ours.shape
    if table.shape != (n, columns + n) or not np.array_equal(table[:, :columns], ours):
        raise NoMatrixError(f"{path} belongs to another version of {spectrum.name}: run shared_noise.py again")
    own_share = ours[:, 5:].sum(axis=1) / fitted[:, 5:].sum(axis=1)  # s / S, from the lower and upper errors
    correlation = table[:, columns:] * np.outer(own_share, own_share)
    if stem.startswith("MIRI_LRS"):
        path = spectrum.with_name(f"{stem}_R100{SHARED_ERROR}.csv")
        if not path.exists():
            raise NoMatrixError(f"{path} is missing: run the driver's extra_errors.py for {target}")
        shared = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
        if not np.array_equal(shared[:, :columns], fitted):  # the two files repeat the total errors
            raise NoMatrixError(f"{path} belongs to another version of {total.name}: run extra_errors.py again")
        share = shared[:, columns:] / (0.5 * fitted[:, 5:].sum(axis=1))[:, None]  # e / S
        correlation += share @ share.T
    np.fill_diagonal(correlation, 1.0)
    order = np.argsort(ours[:, 1])  # as build_survey.load
    return correlation[np.ix_(order, order)]


def file_bytes(blocks: list[Block]) -> bytes:
    """Return the npz the retrieval reads: the fitted bins of every product in order of wavelength.

    Parameters
    ----------
    blocks : list of (group, centre, lower edge, upper edge, depth error, correlation)
        One entry per product: its bins in um and the errors of their depths [nbin], and the correlation of
        these errors [nbin, nbin].

    Returns
    -------
    bytes
        `correlation`, 0 between two products, and `wl_lo`, `wl_hi`, `sigma` and `group` of its rows.
    """
    groups, centres, lows, highs, errors, matrices = zip(*blocks, strict=True)
    ends = np.cumsum([len(wl) for wl in centres])
    correlation = np.zeros((ends[-1], ends[-1]))
    for end, matrix in zip(ends, matrices, strict=True):
        correlation[end - len(matrix) : end, end - len(matrix) : end] = matrix
    order = np.argsort(np.concatenate(centres), kind="stable")  # as the retrieval sorts bins two visits share
    buffer = io.BytesIO()
    np.savez_compressed(
        buffer,
        correlation=correlation[np.ix_(order, order)],
        wl_lo=np.concatenate(lows)[order],
        wl_hi=np.concatenate(highs)[order],
        sigma=np.concatenate(errors)[order],
        group=np.repeat(groups, [len(wl) for wl in centres])[order],
    )
    return buffer.getvalue()
