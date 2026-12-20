"""A_nodark (per-group off-trace median, decompose.py) with the median over all off-trace pixels, as the tool, and over
those with a rate only; and what sets the difference (the off-trace pixels without a rate)."""

import sys
import numpy as np

src = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/analyze.py").read()
sys.argv = [sys.argv[0], "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work", "inj"]
exec(src.split('print("pixels without')[0])
TG = 0.681
Jo = np.asarray(np.load(W / "orig/dump/08_jump_sci.npy", mmap_mode="r")[use])
pdq = None
cds = lambda x: (x[:, -1] - x[:, 0]) / (3 * TG)
A_all = A_good = B = 0.0
nbad_ref = nref = 0
d_all, d_good, slope_bad = [], [], []
for j, c in enumerate(col):
    g = GOOD[:, inj[j], c]
    w = (fu[:, j] - 1)[:, None]
    jo = Jo[:, :, :, c].astype(np.float64)
    gr = GOOD[:, ref[j], c]  # [nu, nref]
    lev_all = np.median(jo[:, :, ref[j]], axis=2)
    lev_good = np.nanmedian(np.where(gr[:, None, :], jo[:, :, ref[j]], np.nan), axis=2)
    A_all += np.sum(np.where(g, w * cds(jo[:, :, inj[j]] - lev_all[:, :, None]), 0))
    A_good += np.sum(np.where(g, w * cds(jo[:, :, inj[j]] - lev_good[:, :, None]), 0))
    rc = np.where(GOOD[:, :, c], cds(jo), np.nan)
    lev_r = np.nanmedian(rc[:, ref[j]], axis=1)
    B += np.sum(np.where(g, w * (rc[:, inj[j]] - lev_r[:, None]), 0))
    d_all.append(np.mean((lev_all[:, -1] - lev_all[:, 0]) / (3 * TG) - lev_r))
    d_good.append(np.mean((lev_good[:, -1] - lev_good[:, 0]) / (3 * TG) - lev_r))
    nbad_ref += int(np.logical_not(gr).sum())
    nref += gr.size
    b = cds(jo[:, :, ref[j]])[np.logical_not(gr)]
    if b.size:
        slope_bad.append(np.median(b) - np.median(lev_r))
print(f"A(level over all off-trace pixels)/B {A_all / B:.6f}; A(level over pixels with a rate)/B {A_good / B:.6f}")
print(
    f"slope of per-group level minus rate-image level, DN/s: all pixels {np.mean(d_all):.3f}, pixels with a rate "
    f"{np.mean(d_good):.3f}; off-trace pixels without a rate {nbad_ref}/{nref} ({100 * nbad_ref / nref:.2f} %), "
    f"their median CDS rate above the level {np.median(slope_bad):.1f} DN/s"
)
