"""Subtract the sky light that a side-column background leaves under the MIRI LRS trace.

The sky under the trace is about 1 % brighter than the mean of the side columns Eureka! subtracts, and it does not dim
in transit. Blank-sky exposures give the difference as a fraction of the side columns' mean, pixel by pixel; Stage 3
subtracts that fraction of each integration's own background (extensive_methods.md "MIRI LRS").
"""

from pathlib import Path
from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray

PAPER = Path(__file__).resolve().parents[2]
# Rate images of the blank skies in electrons/s, flat-fielded, with their number of groups
# (records/reduction_checks/miri_sky_shape/build_blank_skies.py)
BLANK_SKIES = PAPER / "data" / "miri_blank_skies" / "blank_skies.npz"
# The excess falls and changes sign in short ramps. A visit uses the blanks whose number of groups is within this factor
# of its own, and a line in 1 / groups through them.
RAMP_LENGTH_FACTOR = 2.0
MIN_BLANKS = 4  # a line through fewer leaves one degree of freedom or none for the scatter
CLIP = 5.0  # outlier limit of the side columns, in mean absolute differences: p3thresh of templates/miri/S3.ecf
SKY_EXCESS_FILE = "S3_miri_sky_excess.npz"  # written beside the SpecData file


class SkyExcess(NamedTuple):
    """The sky under the trace over the side columns' mean, less 1, on the Stage 3 window."""

    names: NDArray[np.str_]  # the blank-sky exposures used [n]
    correction: NDArray[np.float64]  # the fit at the visit's ramp length [column, row]; 0 where no blank has the pixel
    # The blanks' departures from the fit [n, column, row], scaled so that the root of their sum of squares is the
    # standard error of the correction for one new exposure
    departures: NDArray[np.float64]


def side_mean(values: NDArray[np.float64]) -> float:
    """Return the mean of one row's side pixels after Eureka!'s outlier rejection (`background.fitbg`, degree 0)."""
    good = values[np.isfinite(values)]
    while good.size > 1:
        residual = good - good.mean()
        spread = np.mean(np.abs(np.ediff1d(residual)))
        worst = int(np.argmax(np.abs(residual)))
        if spread == 0 or np.abs(residual[worst]) <= CLIP * spread:
            break
        good = np.delete(good, worst)
    if good.size == 0:
        raise ValueError("a detector row of a blank sky has no finite side pixel; check the Stage 3 window")
    return float(good.mean())


def sky_excess(
    n_groups: int,
    rows: NDArray[np.int_],
    columns: NDArray[np.int_],
    source: int,
    bg_hw: int,
    blanks: Path,
) -> SkyExcess:
    """Fit the sky excess of the blank skies near a visit's ramp length by a + b / groups, at each pixel.

    Parameters
    ----------
    n_groups : int
        Groups per integration of the visit.
    rows, columns : ndarray of int
        Detector rows (dispersion) and columns (cross-dispersion) of the Stage 3 window, in Stage 3's order.
    source : int
        Index in `columns` of the trace.
    bg_hw : int
        Half width of the region left out of the background, in pixels. As in Eureka!, one more column is left out
        after the trace than before it.
    blanks : Path
        File of the blank skies: `sky` [n, row, column] in electrons/s, `n_groups` [n] and `name` [n].

    Returns
    -------
    SkyExcess
        The fit at `n_groups` and the scatter about it.
    """
    with np.load(blanks) as f:
        groups = f["n_groups"]
        use = (groups >= n_groups / RAMP_LENGTH_FACTOR) & (groups <= n_groups * RAMP_LENGTH_FACTOR)
        names, sky = f["name"][use], f["sky"][use].astype(np.float64)
        inverse = 1.0 / groups[use]
    if names.size < MIN_BLANKS:
        raise ValueError(
            f"{names.size} blank skies have a ramp within a factor {RAMP_LENGTH_FACTOR} of {n_groups} groups, fewer "
            f"than {MIN_BLANKS}: add blank-sky exposures of that ramp length to {blanks}"
        )
    window = np.swapaxes(sky[:, rows][:, :, columns], 1, 2)
    offset = np.arange(columns.size) - source
    side = (offset < -bg_hw) | (offset > bg_hw + 1)
    level = np.array([[side_mean(image[side, k]) for k in range(rows.size)] for image in window])
    each = window / level[:, None, :] - 1.0
    seen = np.isfinite(each).any(axis=0)
    values = each[:, seen]
    values = np.where(np.isfinite(values), values, np.nanmedian(values, axis=0))  # flagged in some of the blanks
    design = np.stack([np.ones(names.size), inverse - 1.0 / n_groups], axis=1)  # the intercept is the visit's value
    covariance = np.linalg.inv(design.T @ design)
    fit = covariance @ design.T @ values
    correction, departures = np.zeros(seen.shape), np.zeros(each.shape)
    correction[seen] = fit[0]
    departures[:, seen] = (values - design @ fit) * np.sqrt((1.0 + covariance[0, 0]) / (names.size - 2))
    return SkyExcess(names, correction, departures)


def repair_miri_background() -> None:
    """Make Eureka!'s Stage 3 background subtraction remove the sky excess too, and save the maps it used."""
    from eureka.S3_data_reduction import background

    shipped = background.BGsubtraction
    if getattr(shipped, "removes_sky_excess", False):
        return

    def subtract(data, meta, log, m, isplots=0, group=None):
        data = shipped(data, meta, log, m, isplots, group)
        n_groups = data.attrs["mhdr"]["NGROUPS"]
        excess = sky_excess(n_groups, data.x.values, data.y.values, int(meta.src_ypos), meta.bg_hw, BLANK_SKIES)
        extra = data.bg * excess.correction
        data["flux"] = data.flux.copy(data=data.flux.values - extra.values)
        data["medflux"] = data.medflux.copy(data=data.medflux.values - np.median(extra.values, axis=0))
        data["bg"] = data.bg.copy(data=data.bg.values + extra.values)
        np.savez_compressed(Path(meta.outputdir) / SKY_EXCESS_FILE, **excess._asdict())
        log.writelog(f"  Sky excess under the trace removed, from {excess.names.size} blank skies")
        return data

    subtract.removes_sky_excess = True
    background.BGsubtraction = subtract
