"""Smallest Stage 4 error over its channel median, per light-curve file of every visit on disk.

usage (from the paper folder): python -I all_visits_error_floor.py > logs/all_visits_error_floor.log
"""

import glob

import h5py
import numpy as np

for f in sorted(glob.glob("data/inhouse_reductions/*/*/Stage4_*/*/*/S4_*_LCData.h5")):
    if "superseded" in f:
        continue
    with h5py.File(f, "r") as h:
        e = np.asarray(h["err"][:], float)
    r = e / np.nanmedian(e, axis=1, keepdims=True)
    n05 = np.sum(r < 0.5, axis=0)
    target, det, grid = f.split("/")[2:5]
    print(
        f"{target:22s} {det:8s} {grid:10s} channels {e.shape[0]:4d} integrations {e.shape[1]:6d} "
        f"smallest {np.nanmin(r):.3g} integrations_under_0.5 {np.flatnonzero(n05).tolist()}"
    )
