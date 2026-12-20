"""Residuals near the start and r1 correlations of a white-light fit (one Stage 5 run folder)."""

import glob
import sys
import h5py
import numpy as np
from astropy.table import Table

run = sys.argv[1]
tab = Table.read(glob.glob(run + "/S5_*_Table_Save_white.txt")[0], format="ascii.ecsv")
print(tab.colnames)
t = np.asarray(tab["time"], float)
r = np.ma.filled(np.ma.asarray(tab["lcdata"] - tab["model"], dtype=float), np.nan)
t0 = t[0]
print("kept points", t.size, "first time rel", t0)
print("binned residuals (ppm), 25 integrations a bin, first 2 h")
for a in range(0, 1100, 25):
    seg = r[a : a + 25]
    print(
        f"{a:5d} {(np.mean(t[a : a + 25]) - t0) * 24:6.3f} h {1e6 * np.nanmean(seg):8.0f} +- {1e6 * np.nanstd(seg) / np.sqrt(np.isfinite(seg).sum()):5.0f}"
    )
late = r[1000:]
print(
    "rms of 25-bin means after bin 1000:",
    1e6 * np.nanstd([np.nanmean(late[i : i + 25]) for i in range(0, late.size - 25, 25)]),
)
with h5py.File(glob.glob(run + "/S5_emcee_samples_white.h5")[0], "r") as f:
    print(list(f.keys()))
    key = [k for k in f.keys() if "sample" in k.lower()][0]
    s = np.asarray(f[key][:])
    names = [n.decode() if isinstance(n, bytes) else n for n in f["labels"][:]] if "labels" in f else None
print(s.shape, names)
if s.ndim == 3:
    s = s.reshape(-1, s.shape[-1])
if names:
    i1 = names.index("r1")
    for j, n in enumerate(names):
        print(f"corr(r1, {n}) = {np.corrcoef(s[:, i1], s[:, j])[0, 1]:+.3f}")
