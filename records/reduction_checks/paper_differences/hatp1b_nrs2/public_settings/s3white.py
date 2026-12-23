"""White light curve from a Stage 3 SpecData: sum of optspec over the columns inside the published NRS2 bins
(bins_pub.txt), per integration. usage: s3white.py SPECDATA OUT_LCDATA_LIKE.h5 -- writes an h5 with time,
flux_white, mask_white so wl_compare.py reads it."""
import sys
import h5py
import numpy as np
src, out = sys.argv[1], sys.argv[2]
edges = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/nrs2/bins_pub.txt")
with h5py.File(src) as h:
    opt = np.array(h["optspec"]); w = np.array(h["wave_1d"]); t = np.array(h["time"])
    m = np.array(h["optmask"]).astype(bool)
sel = (w >= edges.min()) & (w <= edges.max())
o = np.where(m, np.nan, opt)[:, sel]
W = np.nanmean(o, axis=1) * sel.sum()
tmp = out + ".tmp"
with h5py.File(tmp, "w") as g:
    g["time"] = t; g["flux_white"] = W; g["mask_white"] = np.logical_not(np.isfinite(W)).astype("i1")
import os
os.replace(tmp, out)
print(out, sel.sum(), "columns")
