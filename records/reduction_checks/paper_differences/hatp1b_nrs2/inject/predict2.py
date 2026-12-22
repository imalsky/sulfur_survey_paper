import numpy as np
exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/inject/diffcheck.py").read().split("i = 235")[0])
ap = np.abs(rows - trace[None]) <= 4
B = ((150, 500), (500, 900), (900, 1300), (1300, 1700), (1700, 1990))
bgs, sds = [], []
for i in (200, 235, 270):
    x = sci[i] - sb[None]
    L = np.zeros_like(x)
    for c in coef[::-1]:
        L = L * x + c
    d = L - L[0][None]
    bg = np.nanmedian(np.where(bgrow[None], d, np.nan), axis=1)
    bgs.append(bg[-1]); sds.append(np.sum(np.where(ap, d[-1], 0), axis=0))
bg = np.median(bgs, axis=0); sd = np.median(sds, axis=0)
print("bg last group by band:", " ".join(f"{np.median(bg[a:b]):+.2f}" for a, b in B), "| all columns", f"{np.median(bg):+.2f}")
print("aperture sum d by band:", " ".join(f"{np.median(sd[a:b]):.0f}" for a, b in B))
print("-n bg/sum d by band:", " ".join(f"{np.median((-9 * bg / sd)[a:b]):+.4f}" for a, b in B))
