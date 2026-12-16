"""Optimal and box depths per column around WASP-166b's suspect bin, from the old Stage 3.

usage: w166_cols.py SPECDATA
"""

import sys

import h5py
import numpy as np

with h5py.File(sys.argv[1]) as f:
    opt, std, mask, wave = (
        f["optspec"][:].astype(float),
        f["stdspec"][:].astype(float),
        f["optmask"][:].astype(bool),
        f["wave_1d"][:],
    )
opt[mask] = np.nan
white = np.nanmedian(std / np.nanmedian(std, axis=0), axis=1)
white = np.array([np.nanmedian(white[max(0, i - 25) : i + 26]) for i in range(len(white))])
in_tr = white < 1.0 - 0.8 * (1.0 - white.min())
out_tr = white > 1.0 - 0.1 * (1.0 - white.min())
print("integrations", len(white), "in", in_tr.sum(), "out", out_tr.sum(), "white depth", round((1 - white.min()) * 1e6))
for c in range(322, 338):
    row = []
    for a in (opt, std):
        n = a[:, c] / np.nanmedian(a[out_tr, c])
        step = np.diff(n[out_tr])
        sc = 1.4826 * np.nanmedian(np.abs(step - np.nanmedian(step))) / np.sqrt(2)
        row.append(f"{(1 - np.nanmedian(n[in_tr])) * 1e6:6.0f} {sc * 1e6:5.0f}")
    r = opt[:, c] / std[:, c]
    print(
        f"col {c} {wave[c]:.4f} um  optimal depth/scatter {row[0]}  box {row[1]}  opt/box median {np.nanmedian(r):.3f} "
        f"in-out {np.nanmedian(r[in_tr]) / np.nanmedian(r[out_tr]) - 1:+.5f}  masked {int(mask[:, c].sum())}"
    )
