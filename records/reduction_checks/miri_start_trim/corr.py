"""Correlation of r1 with the other white-light parameters, from the emcee samples file."""

import glob
import sys
import h5py
import numpy as np

with h5py.File(glob.glob(sys.argv[1] + "/S5_emcee_samples_white.h5")[0], "r") as f:
    names = [k for k in f.keys() if k != "sample"]
    d = {k: np.asarray(f[k][:], float) for k in names}
for k in names:
    print(
        f"corr(r1, {k:12s}) = {np.corrcoef(d['r1'], d[k])[0, 1]:+.3f}   corr(r0, {k:12s}) = {np.corrcoef(d['r0'], d[k])[0, 1]:+.3f}"
    )
print("r1 quantiles 1/16/50/84/99:", np.percentile(d["r1"], [1, 16, 50, 84, 99]))
