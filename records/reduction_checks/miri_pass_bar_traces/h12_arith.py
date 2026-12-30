"""HAT-P-12b MIRI: pass-bar arithmetic without refits (bins dropped; published reductions against each other)."""

import numpy as np
import pandas as pd

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
b = pd.read_csv(W + "scratch/par/w80_miri/h12_prod_bins.csv")


def bar(d_o, e_o, d_p, e_p, x):
    s = np.hypot(e_o, e_p)
    off = np.sum((d_o - d_p) / s**2) / np.sum(1 / s**2)
    diff = d_o - off - d_p
    r = diff / s
    xc = x - x.mean()
    coef, cov = np.polyfit(xc, diff, 1, w=1 / s, cov="unscaled")
    chi = np.sum(((diff - np.polyval(coef, xc)) / s) ** 2) / (len(x) - 2)
    return dict(
        offset=round(off, 1),
        med=round(np.median(np.abs(r)), 3),
        f2=round(np.mean(np.abs(r) > 2), 3),
        ratio=round(np.median(e_o / e_p), 3),
        slope=round(coef[0], 1),
        slope_sig=round(abs(coef[0]) / np.sqrt(cov[0, 0] * chi), 2),
    )


x, dp, ep, do, eo = b.wave.values, b.d_pub_ppm.values, b.e_pub_ppm.values, b.d_ours_raw_ppm.values, b.e_ours_ppm.values
print("all 25 bins          ", bar(do, eo, dp, ep, x))
for drop, name in (([0], "without bin 0 (5.17-5.35)"), ([24], "without bin 24"), ([0, 24], "without bins 0 and 24")):
    k = np.setdiff1d(np.arange(len(x)), drop)
    print(f"{name:21s}", bar(do[k], eo[k], dp[k], ep[k], x[k]))


# straight-line slope of each spectrum alone, 5-10 um, weighted (descriptive)
def slope(xx, d, e):
    c, cov = np.polyfit(xx - xx.mean(), d, 1, w=1 / e, cov="unscaled")
    return round(c[0], 1), round(np.sqrt(cov[0, 0]), 1)


rows = [
    ln.split()[:4]
    for ln in open(W + "records/published_spectra/raw/HAT-P-12b/HAT_P_12_b_3.10993_6155_2.tbl")
    if ln.strip() and ln[0] not in "\\|"
]
t = pd.DataFrame([[float(r[0]), float(r[2]), float(r[3])] for r in rows])
t = t[(t[0] > 5.17) & (t[0] < 9.98)]
print(
    "slope ppm/um, 5.17-9.98 um: CASCADe",
    slope(x, dp, ep),
    " ours",
    slope(x, do, eo),
    " TEATRO",
    slope(t[0].values, t[1].values * 1e4, t[2].values * 1e4),
)
