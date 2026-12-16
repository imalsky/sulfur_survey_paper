"""Columns of one bin whose flux or depth differs between two Stage 3 arms.

usage: bin_columns.py RUN DET ARM_A ARM_B WAVE
"""

import pathlib, sys
import numpy as np, xarray as xr

run, det, A, B, wave0 = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
lo, hi = np.loadtxt(run / det / "bins_R100.txt", unpack=True)
k = int(np.flatnonzero((lo <= wave0) & (wave0 < hi))[0])
inside, outside = slice(260, 480), np.r_[0:190, 550:685]  # well inside the transit; baseline


def load(arm):
    """Return wavelength, masked optimal spectrum, box spectrum and column index from the newest Stage 3 file."""
    f = sorted((run / det / f"Stage3_{arm}").glob("S3_*/ap*/*SpecData.h5"), key=lambda p: p.stat().st_mtime)[-1]
    with xr.open_dataset(f, engine="h5netcdf") as ds:
        return (
            ds["wave_1d"].to_numpy(),
            np.where(ds["optmask"].to_numpy().astype(bool), np.nan, ds["optspec"].to_numpy()),
            ds["stdspec"].to_numpy(),
            ds["x"].to_numpy(),
        )


wave, oa, ba, x = load(A)
_, ob, bb, _ = load(B)
cols = np.flatnonzero((wave >= lo[k]) & (wave < hi[k]))
depth = lambda s: (1 - np.nanmedian(s[inside], axis=0) / np.nanmedian(s[outside], axis=0)) * 1e6
print(
    f"bin {lo[k]:.4f}-{hi[k]:.4f} um, {cols.size} columns; bin depth (median in/out): "
    f"{A} {depth(np.nanmean(oa[:, cols], axis=1)[:, None])[0]:.0f}, "
    f"{B} {depth(np.nanmean(ob[:, cols], axis=1)[:, None])[0]:.0f}; "
    f"box {depth(np.nanmean(ba[:, cols], axis=1)[:, None])[0]:.0f}"
)
da, db, dbox = depth(oa[:, cols]), depth(ob[:, cols]), depth(ba[:, cols])
ratio = np.nanmedian(ob[:, cols], axis=0) / np.nanmedian(oa[:, cols], axis=0)
boxratio = np.nanmedian(oa[:, cols], axis=0) / np.nanmedian(ba[:, cols], axis=0)
print(
    f"columns around: median depth {np.median(da):.0f} ppm, "
    f"scatter {1.4826 * np.median(np.abs(da - np.median(da))):.0f} ppm"
)
for j, c in enumerate(cols):
    if abs(ratio[j] - 1) > 0.003 or abs(db[j] - da[j]) > 300:
        print(
            f"  subarray column {int(x[c])}: flux {B}/{A} {ratio[j]:.4f}; "
            f"depth {A} {da[j]:.0f}, {B} {db[j]:.0f}, box {dbox[j]:.0f}; "
            f"optimal/box flux in {A} {boxratio[j]:.4f}; "
            f"masked points {A} {int(np.isnan(oa[:, c]).sum())}, {B} {int(np.isnan(ob[:, c]).sum())}"
        )
