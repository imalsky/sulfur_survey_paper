import glob, json
import h5py
import numpy as np
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
D = f"{P}/data/inhouse_reductions/WASP-96b"
for det in ("nrs1", "nrs2"):
    s3 = sorted(glob.glob(f"{D}/{det}/Stage3/S3_*"))[-1]
    masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
    with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
        x, w, fl = f["x"][:].astype(int), f["wave_1d"][:], f["optspec"][:].astype(float)
    with h5py.File(glob.glob(f"{D}/{det}/Stage4_pub/*/*/S4_*LCData.h5")[0]) as f:
        lo, hi, lc = f["wave_low"][:], f["wave_hi"][:], f["data"][:].astype(float)
    good = np.logical_not(np.isin(x, masked))
    out = np.array([np.nansum(fl[:, good & (w >= a) & (w < b)], axis=1) for a, b in zip(lo, hi)])
    r = out / lc - 1
    bad = np.argwhere(np.abs(r) > 1e-3)
    print(det, "median |r|", np.nanmedian(np.abs(r)), "cells |r|>1e-3:", len(bad), bad[:5].tolist(),
          "NaN in LCData:", int(np.isnan(lc).sum()), "lc at bad:", [lc[tuple(b)] for b in bad[:3]])
