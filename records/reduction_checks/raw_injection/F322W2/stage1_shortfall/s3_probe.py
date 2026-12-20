"""Stage-3-like box extraction on the rateints: per column a degree-1 background in row fitted beyond bg_hw 14 rows of
the trace row (7-sigma clipping, as templates/nircam/S3.ecf bg_deg 1, p3thresh 7), sum of rate - background within
spec_hw 9 rows. Ratio sum(F_v - F_orig) / sum((f-1) F_orig). Approximates Eureka! (per-column trace row from the
injection table, box sum on pixels with a rate in both instead of optimal extraction).
usage: s3_probe.py VARIANT
"""

import sys
import numpy as np

V = sys.argv[1]
src = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/analyze.py").read()
sys.argv = [sys.argv[0], "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work", V]
exec(src.split('print("pixels without')[0])
y = np.arange(64)
win = (y >= 5) & (y < 64)
num = den = 0.0
rn = np.zeros(25)
rd = np.zeros(25)  # by row offset -12..12 from the trace
bg_minus_med = []
for j, c in enumerate(col):
    t0 = trace[j]
    bgr = win & (np.abs(y - t0) > 14)
    ap = np.abs(y - t0) <= 9
    g = GOOD[:, :, c]
    F = {}
    bgv = np.empty(_r0.shape[0])
    resid = {"o": np.empty(_r0[:, :, c].shape), "v": np.empty(_r0[:, :, c].shape)}
    for name, r in (("o", _r0), ("v", _r1)):
        img = r[:, :, c].astype(np.float64)  # [nu, ny]
        out = np.empty(img.shape[0])
        for n in range(img.shape[0]):
            m = bgr & g[n]
            for _ in range(5):
                cf = np.polyfit(y[m], img[n, m], 1)
                res = img[n] - np.polyval(cf, y)
                s = 1.4826 * np.median(np.abs(res[m] - np.median(res[m])))
                keep = m & (np.abs(res) < 7 * s)
                if keep.sum() == m.sum():
                    break
                m = keep
            if name == "o":
                bgv[n] = np.polyval(cf, t0) - np.median(img[n, m])
            resid[name][n] = img[n] - np.polyval(cf, y)
            out[n] = np.sum(np.where(ap & g[n], img[n] - np.polyval(cf, y), 0))
        F[name] = out
    num += np.sum(F["v"] - F["o"])
    bg_minus_med.append(np.mean(bgv))
    for k, dy in enumerate(range(-12, 13)):
        yy = t0 + dy
        if 0 <= yy < 64:
            gg = g[:, yy]
            rn[k] += np.sum(np.where(gg, resid["v"][:, yy] - resid["o"][:, yy], 0))
            rd[k] += np.sum(np.where(gg, (fu[:, j] - 1) * resid["o"][:, yy], 0))
    den += np.sum((fu[:, j] - 1) * F["o"])
print(f"{V}: Stage-3-like box extraction, recovered over intended {num / den:.6f}")
print(
    "linear background at the trace row minus the median of the background rows: mean %.3f DN/s" % np.mean(bg_minus_med)
)
core = slice(12 - 2, 12 + 3)
print(
    "rows within 2 of the trace: %.6f; rows 3-9 from it: %.6f"
    % (rn[core].sum() / rd[core].sum(), (rn[3:10].sum() + rn[15:22].sum()) / (rd[3:10].sum() + rd[15:22].sum()))
)
print("by row offset -12..12:", " ".join(f"{a / b:.4f}" for a, b in zip(rn, rd)))
print("share of the intended change by row offset:", " ".join(f"{b / rd.sum():.4f}" for b in rd))
