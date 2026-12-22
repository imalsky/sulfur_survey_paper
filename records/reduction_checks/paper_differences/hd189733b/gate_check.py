"""Gate: the box background difference from process_opt.py (dbox_sparta_ni) against the box emulation of
process_bg322.py (sparta - eu = col_zh - rowoff_box - eu), per column and per bin, segment 001."""
import glob

import h5py
import numpy as np

O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
a = np.load(f"{O}/out/seg001.npz")
b = np.load(f"{O}/outopt322/opt_seg001.npz")
old = (a["col_zh"] - a["rowoff_box"]) - a["eu"]  # spectrum change sparta - eu in the box emulation
new = -b["dbox_sparta_ni"]                        # delta is B_eu - B_X, so the spectrum change X - eu is +delta
new = b["dbox_sparta_ni"]
good = np.isfinite(old).all(0)
print("columns finite in old:", good.sum(), "of", good.size)
print("median old, new:", np.median(old[:, good]), np.median(new[:, good]))
r = np.corrcoef(old[:, good].ravel(), new[:, good].ravel())[0, 1]
print("pixelwise corr:", r)
d = old[:, good] - new[:, good]
print("median |old - new| / median |old|:", np.median(np.abs(d)) / np.median(np.abs(old[:, good])))
# time series of the column-summed change, detrended
so, sn = old[:, good].sum(1), new[:, good].sum(1)
print("sum series corr:", np.corrcoef(so - so.mean(), sn - sn.mean())[0, 1], "std old, new:", so.std(), sn.std())
H = glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/nrcalong/Stage3/S3_*/ap9_bg14/*SpecData.h5")[0]
with h5py.File(H, "r") as h:
    opt = h["optspec"][:749]
print("box eu / optspec median per column (ratio of flux scales):", np.median(a["eu"][:, good] / opt[:, good]))
