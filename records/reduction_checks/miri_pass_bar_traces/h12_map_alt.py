"""HAT-P-12b MIRI: the four statistics if the CASCADe spectrum were on our map (edges x.0-x.2 um), not specwcs_0006.

Published depths and errors (archive table, centres 5.1, 5.3, ... um) are interpolated linearly to the centres of
our fitted bins; a screen, not a re-binning.
"""

import numpy as np
import pandas as pd

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
rows = [
    ln.split()[:5]
    for ln in open(W + "records/published_spectra/raw/HAT-P-12b/HAT_P_12_b_3.10993_6155_1.tbl")
    if ln.strip() and ln[0] not in "\\|"
]
pub = np.array([[float(r[0]), float(r[2]) * 1e4, float(r[3]) * 1e4] for r in rows])  # um, ppm, ppm
b = pd.read_csv(W + "scratch/par/w80_miri/results_hatp12b_bins.csv")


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


for v, g in b.groupby("variant", sort=False):
    x = g.wave.to_numpy()
    dp, ep = np.interp(x, pub[:, 0], pub[:, 1]), np.interp(x, pub[:, 0], pub[:, 2])
    print(
        f"{v:20s} pinned (0006):  {bar(g.d_ours_raw_ppm.to_numpy(), g.e_ours_ppm.to_numpy(), g.d_pub_ppm.to_numpy(), g.e_pub_ppm.to_numpy(), x)}"
    )
    print(f"{'':20s} current map:    {bar(g.d_ours_raw_ppm.to_numpy(), g.e_ours_ppm.to_numpy(), dp, ep, x)}")
