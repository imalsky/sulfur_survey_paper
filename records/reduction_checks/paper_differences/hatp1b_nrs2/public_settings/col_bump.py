"""Per-column contribution to the figure's ingress bump (integrations 520-600 of our time axis).

For each column of production Stage 3 (optspec, optmask as nan), the excess flux in the window over a linear
interpolation of each column's ratio to the summed light curve, in units of the white flux (ppm of white).
Prints the columns with the largest |excess| and the total over all, unmasked, masked columns. Writes
r9/col_bump.csv."""
import h5py
import numpy as np

S3 = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/nrs2/Stage3/"
      "S3_2026-12-18_hatp1b_nrs2_run1/ap4_bg8/S3_hatp1b_nrs2_ap4_bg8_SpecData.h5")
with h5py.File(S3) as h:
    opt = np.array(h["optspec"])
    msk = np.array(h["optmask"]).astype(bool)
    x = np.array(h["x"])
    w = np.array(h["wave_1d"])
print("masked fraction", msk.mean(), "columns with any mask", (msk.any(0)).sum(), "fully masked", msk.all(0).sum())
raw = opt.copy()
W = np.nansum(np.where(msk, np.nan, opt), axis=1)  # our white-like sum, masked pixels dropped
win = np.arange(520, 600)
side = np.r_[np.arange(440, 520), np.arange(600, 680)]
rows = []
for c in range(opt.shape[1]):
    r = raw[:, c] / W
    good = np.isfinite(r)
    if good[side].sum() < 40:
        continue
    p = np.polyfit(side[good[side]], r[side][good[side]], 2)
    ex = np.nanmean(r[win] - np.polyval(p, win))  # fraction of white flux
    nm = msk[win, c].sum()
    rows.append((c, x[c], w[c], ex * 1e6, nm, msk[:, c].sum(), np.nanmedian(r) * 1e6))
a = np.array(rows)
np.savetxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r9/col_bump.csv", a,
           delimiter=",", header="i,x,wave,excess_ppm_of_white,nmask_window,nmask_all,share_ppm", fmt="%.6g")
o = np.argsort(-np.abs(a[:, 3]))
print("largest |excess| columns: i x wave excess_ppm nmask_win nmask_all share_ppm")
for k in o[:20]:
    print(" ".join(f"{v:.4g}" for v in a[k]))
print("sum of all column excesses (ppm of white):", a[:, 3].sum())
print("sum over columns with any mask in window:", a[a[:, 4] > 0, 3].sum(), " n", (a[:, 4] > 0).sum())
