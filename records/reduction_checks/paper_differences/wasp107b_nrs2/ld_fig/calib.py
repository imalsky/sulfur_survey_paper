"""Sing et al. 2024 Extended Data Fig. 3 (publisher file e6.jpg, 2125x1111): axis calibration from the tick marks, and
validation on the blue model lines against our own Stagger mu_min 0 coefficients on their bins (ld_coeffs.csv
stagger_mu00 = 'model', sing_mu00 = 'model + offset'). Writes calib.json and calib.log.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from PIL import Image

HERE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/ld_fig"
IMG = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/arxiv_src/e6.jpg"
a = np.asarray(Image.open(IMG).convert("RGB")).astype(float)
dark = a.sum(2) < 300


def groups(idx):
    out, cur = [], [idx[0]]
    for i in idx[1:]:
        if i - cur[-1] <= 1:
            cur.append(i)
        else:
            out.append(np.mean(cur))
            cur = [i]
    out.append(np.mean(cur))
    return np.array(out)


# x ticks below panel b (outward ticks, rows 997-1005), 2.7 to 5.2 by 0.1
xt = groups(np.where(dark[997:1006].sum(0) >= 6)[0])
xt = xt[xt >= 120]
assert len(xt) == 26, xt
xv = 2.7 + 0.1 * np.arange(26)
cx = np.polyfit(xv, xt, 1)
# y ticks on the left axis (columns 118-126)
yt = groups(np.where(dark[:, 118:127].sum(1) >= 6)[0])
ya = yt[yt < 500]
yb = yt[yt > 500]
assert len(ya) == 6 and len(yb) == 11, (ya, yb)
cya = np.polyfit(0.5 - 0.1 * np.arange(6), ya, 1)
cyb = np.polyfit(1.0 - 0.1 * np.arange(11), yb, 1)
res = {"x_px_per_um": cx[0], "x0": cx[1], "x_rms_px": float(np.std(np.polyval(cx, xv) - xt)),
       "ya": list(cya), "ya_rms_px": float(np.std(np.polyval(cya, 0.5 - 0.1 * np.arange(6)) - ya)),
       "yb": list(cyb), "yb_rms_px": float(np.std(np.polyval(cyb, 1.0 - 0.1 * np.arange(11)) - yb))}
json.dump(res, open(f"{HERE}/calib.json", "w"), indent=1)

# blue model lines: pixels with B high, R low; per column, the y of each blue run
blue = (a[..., 2] > 180) & (a[..., 0] < 140) & (a[..., 1] > 90) & (a[..., 1] < 200)
ld = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope/logs/ld_coeffs.csv")
lines = [json.dumps(res)]
for panel, (lo, hi), cy, qk in (("a", (20, 480), cya, "q1"), ("b", (525, 988), cyb, "q2")):
    model = ld[f"stagger_mu00_{qk}"].to_numpy()
    offs = ld[f"sing_mu00_{qk}"].to_numpy()
    xs = np.polyval(cx, ld.wave.to_numpy())
    d_model, d_offs = [], []
    for x, m, o in zip(xs, model, offs):
        c = int(round(x))
        col = np.where(blue[lo:hi, c])[0] + lo
        if len(col) == 0:
            continue
        ys = groups(col)
        qv = (ys - cy[1]) / cy[0]
        # nearest blue run to each prediction
        d_model.append(qv[np.argmin(np.abs(qv - m))] - m)
        d_offs.append(qv[np.argmin(np.abs(qv - o))] - o)
    d_model, d_offs = np.array(d_model), np.array(d_offs)
    lines.append(f"panel {panel} ({qk}): blue line minus our Stagger mu0 model: median {np.median(d_model):+.4f}, "
                 f"MAD {1.4826 * np.median(np.abs(d_model - np.median(d_model))):.4f} (n {len(d_model)}); "
                 f"minus model+offset: median {np.median(d_offs):+.4f}, MAD "
                 f"{1.4826 * np.median(np.abs(d_offs - np.median(d_offs))):.4f}; one pixel = {1 / abs(cy[0]):.4f}")
with open(f"{HERE}/calib.log", "w") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
