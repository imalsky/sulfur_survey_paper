"""Reproduction check: stdspec (box sum, no profile) of a one-segment Stage 3 rerun against production, same integrations.
usage: compare_std.py RERUN_SPECDATA"""
import glob
import sys

import h5py
import numpy as np

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD209458b_F444W/nrcalong/Stage3"
prod = glob.glob(f"{P}/S3_*/ap5_bg15/*SpecData.h5")[0]
with h5py.File(prod) as a, h5py.File(sys.argv[1]) as b:
    ta, tb = a["time"][()], b["time"][()]
    idx = np.searchsorted(ta, tb)
    print(f"rerun {tb.size} integrations, matched times max |dt| {np.max(np.abs(ta[idx]-tb))*86400:.3f} s")
    bad = []
    for k in ("stdspec", "skylev", "optspec", "opterr"):
        x, y = a[k][()][idx], b[k][()]
        r = (y - x) / np.where(x != 0, np.abs(x), 1)
        print(f"{k:8s} identical {np.mean(x == y):.4f}  median |rel diff| {np.nanmedian(np.abs(r)):.2e}  max {np.nanmax(np.abs(r)):.2e}"
              f"  mean rel diff {np.nanmean(r):+.2e}")
        if k in ("stdspec", "skylev") and not np.nanmedian(np.abs(r)) < 1e-6:
            bad.append(k)
if bad:
    sys.exit(f"REPRO_FAIL: {bad} differ from production")
print("REPRO_OK: stdspec and skylev match production (median relative difference under 1e-6)")
