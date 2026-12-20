"""Split each variant's change in the four statistics into its depth part and its error part (no refit).

usage: python -I decompose.py BINS_CSV   (the *_bins.csv of stats.py; its first variant is the control)
Rows: variant depths with control errors, then control depths with variant errors.
"""

import sys

import numpy as np
import pandas as pd


def bar(d_o, e_o, d_p, e_p, x):
    s = np.hypot(e_o, e_p)
    off = np.sum((d_o - d_p) / s**2) / np.sum(1 / s**2)
    diff = d_o - off - d_p
    r = diff / s
    xc = x - x.mean()
    coef, cov = np.polyfit(xc, diff, 1, w=1 / s, cov="unscaled")
    chi = np.sum(((diff - np.polyval(coef, xc)) / s) ** 2) / (len(x) - 2)
    return (
        round(float(np.median(np.abs(r))), 3),
        round(float(np.mean(np.abs(r) > 2)), 3),
        round(float(np.median(e_o / e_p)), 3),
        round(float(abs(coef[0]) / np.sqrt(cov[0, 0] * chi)), 2),
    )


b = pd.read_csv(sys.argv[1])
names = list(dict.fromkeys(b.variant))
c = b[b.variant == names[0]].reset_index(drop=True)
print("columns: median|r|, frac>2, err ratio, slope/scaled err")
for v in names[1:]:
    g = b[b.variant == v].reset_index(drop=True)
    print(
        f"{v:12s} depths only {bar(g.d_ours_raw_ppm, c.e_ours_ppm, c.d_pub_ppm, c.e_pub_ppm, c.wave)}"
        f"   errors only {bar(c.d_ours_raw_ppm, g.e_ours_ppm, c.d_pub_ppm, c.e_pub_ppm, c.wave)}"
    )
