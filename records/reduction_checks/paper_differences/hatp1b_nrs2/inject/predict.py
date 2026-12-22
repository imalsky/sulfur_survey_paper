"""Predicted excess of the pedestal-held injection if the level it holds (median linearised increment of rows >= 10,
superbias subtracted, no reference-pixel correction) is not a level the pipeline keeps: eps = -n_ap * bg / sum_ap(d),
last group, integrations 200-270, by column band (as s2diag.py)."""
import numpy as np
exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/inject/diffcheck.py").read().split("i = 235")[0])
ap = np.abs(rows - trace[None]) <= 4
eps = []
for i in range(200, 270):
    x = sci[i] - sb[None]
    L = np.zeros_like(x)
    for c in coef[::-1]:
        L = L * x + c
    d = L - L[0][None]
    bg = np.nanmedian(np.where(bgrow[None], d, np.nan), axis=1)
    eps.append(-ap.sum(0) * bg[-1] / np.sum(np.where(ap, d[-1], 0), axis=0))
eps = np.median(np.array(eps), axis=0)
print("predicted recovery error by column band " + "  ".join(f"{np.median(eps[lo:hi]):+.4f}" for lo, hi in ((150, 500), (500, 900), (900, 1300), (1300, 1700), (1700, 1990))))
