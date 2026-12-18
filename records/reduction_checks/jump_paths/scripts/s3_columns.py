"""Columns whose Stage 3 optimal flux differs between two jump paths, with the Stage 1 flags behind them.

usage: s3_columns.py WORK_DIR INPUT METHOD_A METHOD_B
"""

import glob
import sys

import h5py
import numpy as np
from astropy.io import fits

work, inp, ma, mb = sys.argv[1:5]
JUMP = 4


def spec(m):
    """Return optimal spectrum, wavelengths and columns of one Stage 3 run."""
    f = glob.glob(f"{work}/runs/{inp}_{m}/s3/S3_*/ap*/S3_*_SpecData.h5")[0]
    with h5py.File(f, "r") as h:
        return np.asarray(h["optspec"][:], float), np.asarray(h["wave_1d"][:], float), np.asarray(h["x"][:], int)


def s1(m):
    """Return GROUPDQ (None when no jump file), rate and DQ of one Stage 1 run."""
    d = glob.glob(f"{work}/runs/{inp}_{m}/s1/S1_*/")[0]
    j = glob.glob(d + "*_jump.fits")
    r = glob.glob(d + "*rateints.fits")[0]
    g = fits.getdata(j[0], "GROUPDQ") if j else None
    return g, fits.getdata(r, "SCI"), fits.getdata(r, "DQ")


A, w, x = spec(ma)
B, _, _ = spec(mb)
ga, ra, da = s1(ma)
gb, rb, db = s1(mb)
rel = A / B - 1
lev = np.median(rel, axis=0) * 1e6
rms = np.std(rel, axis=0) * 1e6
print(f"{inp}: {ma} vs {mb}, {x.size} columns; columns with |level| > 100 ppm or per-int rms > 100 ppm:")
idx = np.nonzero((np.abs(lev) > 100) | (rms > 100))[0]
print(f"  {idx.size} columns; identical columns (all ints): {int((np.abs(rel) == 0).all(axis=0).sum())}")
for j in idx[np.argsort(-np.abs(lev[idx]))][:15]:
    col = x[j]
    ints_diff = np.nonzero(np.abs(rel[:, j]) > 1e-6)[0]
    fa = ((ga[:, :, :, col] & JUMP) > 0).any(axis=1) if ga is not None else np.zeros((A.shape[0], 32), bool)
    fb = ((gb[:, :, :, col] & JUMP) > 0).any(axis=1) if gb is not None else np.zeros((A.shape[0], 32), bool)
    rows_only_b = sorted(set(np.nonzero(fb & np.logical_not(fa))[1].tolist()))
    rows_only_a = sorted(set(np.nonzero(fa & np.logical_not(fb))[1].tolist()))
    print(
        f"  col {col} ({w[j]:.4f} um): level {lev[j]:+.0f} ppm, rms {rms[j]:.0f}; ints differing {ints_diff.size}"
        f" {ints_diff[:8].tolist()}; rows flagged only by {mb}: {rows_only_b}; only by {ma}: {rows_only_a}"
    )
    for row in rows_only_b[:4]:
        nflag = int((fb[:, row] & np.logical_not(fa[:, row])).sum())
        print(
            f"      row {row}: flagged in {nflag} ints by {mb} only;"
            f" {mb} rate median {np.nanmedian(rb[:, row, col]):.1f},"
            f" {ma} {np.nanmedian(ra[:, row, col]):.1f}; NaN ints {mb} {int(np.isnan(rb[:, row, col]).sum())}, {ma}"
            f" {int(np.isnan(ra[:, row, col]).sum())}; DQ or {np.bitwise_or.reduce(db[:, row, col])}"
        )
