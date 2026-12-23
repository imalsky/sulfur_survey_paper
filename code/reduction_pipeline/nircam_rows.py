"""Subtract the row-by-row 1/f noise of the NIRCam grism frames, measured in the columns that get no starlight.

In each integration every detector row sits on its own level, which all wavelengths then share. Stage 3 subtracts the
median of the row's unlit columns before anything else (extensive_methods.md "Reduction settings and their sources").
Eureka! 1.4's own `bg_row_by_row` runs before the bad pixels are masked and fails.
"""

import numpy as np

N_COLUMNS = 2048  # a NIRCam grism frame is as wide as the detector, so `unlit_columns` are detector columns
DO_NOT_USE = 1  # the data-quality bit of a pixel to leave out


def repair_row_noise(unlit_columns: list[int]) -> None:
    """Make Eureka!'s Stage 3 subtract the median of columns [first, last) of each row, per integration, on reading."""
    from eureka.S3_data_reduction import nircam  # noqa: PLC0415  (only Stage 3 loads Eureka!)

    shipped = nircam.read
    if getattr(shipped, "subtracts_row_noise", False):
        return
    first, last = unlit_columns

    def read(filename, data, meta, log):
        data, meta, log = shipped(filename, data, meta, log)
        flux = data["flux"].values
        if flux.shape[2] != N_COLUMNS:
            raise ValueError(f"{filename}: {flux.shape[2]} columns, not {N_COLUMNS}: unlit_columns do not apply")
        unlit = flux[:, :, first:last].astype(np.float64)
        unlit[(data["dq"].values[:, :, first:last] & DO_NOT_USE) != 0] = np.nan
        unlit[np.logical_not(np.isfinite(unlit))] = np.nan
        seen = np.isfinite(unlit).any(axis=2)
        if not seen[:, meta.ywindow[0] : meta.ywindow[1]].all():
            raise ValueError(f"{filename}: a row of ywindow {meta.ywindow} has no good pixel in columns {first}-{last}")
        level = np.zeros(
            seen.shape, flux.dtype
        )  # a row outside the window, such as a reference row, may have no good pixel
        level[seen] = np.nanmedian(unlit[seen], axis=1)
        data["flux"].values = flux - level[:, :, None]
        log.writelog(f"  Row medians of columns {first}-{last - 1} subtracted")
        return data, meta, log

    read.subtracts_row_noise = True
    nircam.read = read
