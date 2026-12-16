"""Pixels of the median frame that the repaired outlier test changes, once the gain map is cut right.

usage: clean_changes.py GRID_DIR TARGET DET   (compares variants D1 and D5 with C; see repair_grid.py)
"""

import glob
import sys

import h5py
import numpy as np

grid, target, det = sys.argv[1:4]
CORE_HALF_ROWS = 2  # rows around the trace peak counted as the core
PROFILE_CHANGE = 0.01  # a column whose optimal-to-box flux ratio moves by more than this is listed


def load(name):
    """Read the optimal and box spectra and the median frame of one variant's Stage 3 file."""
    hits = glob.glob(f"{grid}/{name}/data/inhouse_reductions/{target}/{det}/Stage3/S3_*/ap*/*SpecData.h5")
    if len(hits) != 1:
        raise SystemExit(f"{name}: expected one SpecData file, found {len(hits)}")
    with h5py.File(hits[0]) as f:
        return {k: f[k][:] for k in ("optspec", "stdspec", "medflux")}


ref = load("C")
peak = np.nanargmax(np.nanmedian(ref["medflux"], axis=1))
core = np.abs(np.arange(ref["medflux"].shape[0]) - peak) <= CORE_HALF_ROWS
ratio_ref = np.nanmedian(ref["optspec"] / ref["stdspec"], axis=0)
print(f"{target} {det}: frame {ref['medflux'].shape}, trace peak at row {peak}")
for name in ("D1", "D5"):
    d = load(name)
    rel = d["medflux"] / ref["medflux"] - 1.0
    changed = np.abs(np.nan_to_num(rel)) > 1e-6
    big = changed & (np.abs(rel) > 0.05)
    ratio = np.nanmedian(d["optspec"] / d["stdspec"], axis=0)
    moved = np.flatnonzero(np.abs(ratio / ratio_ref - 1.0) > PROFILE_CHANGE)
    print(
        f"  {name}: pixels changed {changed.sum()}, in the {2 * CORE_HALF_ROWS + 1} core rows {changed[core].sum()}, "
        f"by more than 5 % {big.sum()} (core {big[core].sum()}); columns whose optimal/box flux moved > 1 %: "
        f"{len(moved)} {[(int(c), round(float(ratio[c] / ratio_ref[c]), 3)) for c in moved[:8]]}"
    )
    rows, cols = np.nonzero(big & core[:, None])
    print(
        "     core pixels changed by more than 5 % (row, column, change): "
        + ", ".join(f"({r}, {c}, {rel[r, c]:+.2f})" for r, c in list(zip(rows, cols))[:10])
    )
