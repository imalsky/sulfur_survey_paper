"""Pass-bar arithmetic on the production depths with our errors rescaled (no refit)."""

import numpy as np
import pandas as pd

b = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w80_miri/prod_check_bins.csv")
d_pub, e_pub = b.d_pub_ppm.to_numpy(), b.e_pub_ppm.to_numpy()
d_raw = b.d_ours_minus_offset_ppm.to_numpy()
e0 = b.e_ours_ppm.to_numpy()


def bar(e_ours):
    s = np.hypot(e_ours, e_pub)
    w = 1 / s**2
    off = np.sum(w * (d_raw - d_pub)) / np.sum(w)
    r = (d_raw - off - d_pub) / s
    return np.median(np.abs(r)), np.mean(np.abs(r) > 2), np.median(e_ours / e_pub)


for name, e in [("as is", e0), ("ours x 1/0.671", e0 / 0.6708), ("ours = published per bin", e_pub)]:
    print(name, ["%.3f" % v for v in bar(e)])
# smallest uniform scale that passes the median test
for k in np.arange(1.0, 2.01, 0.05):
    m = bar(e0 * k)[0]
    if m < 0.5:
        print("uniform scale passing median:", round(k, 2), round(m, 3))
        break
print(
    "rms(ours-offset-pub) ppm",
    np.sqrt(np.mean((d_raw - d_pub - np.average(d_raw - d_pub, weights=1 / (e0**2 + e_pub**2))) ** 2)),
)
print("corr(e_ours,e_pub)", np.corrcoef(e0, e_pub)[0, 1])
