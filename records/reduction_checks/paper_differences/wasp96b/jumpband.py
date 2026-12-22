"""jumpband.py DET NAME...: JUMP-flagged groups per pixel (s1_seg.py jumps npz) inside the reset-artifact band
(true placement) vs outside, integrations 1-65, rows within the box (ypos +- 4) and columns 600/50-2040."""
import os
import sys

import numpy as np

DET = sys.argv[1]
mx = 62 if DET == "nrs1" else 58
ypos = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/out/raw/" + DET + "_E.npz")["ypos"]
x0 = 600 if DET == "nrs1" else 50
for name in sys.argv[2:]:
    f = f"/scratch/imalsky/w96on/s1/{name}/{name}_{DET}_jumps.npz"
    if not os.path.exists(f):
        print(DET, name, "no jumps file yet")
        continue
    j = np.load(f)["jumps"].astype(float)
    n, ny, nx = j.shape
    rows = np.arange(ny)[:, None]
    inbox = np.abs(rows - ypos[None, :]) <= 4
    inbox[:, :x0] = False
    inbox[:, 2040:] = False
    b_in = b_out = c_in = c_out = 0.0
    for i in range(1, 66):
        jj = i + 1
        band = np.zeros((ny, nx), bool)
        band[max(mx - (jj + 2), 0):max(min(mx - jj, ny), 0)] = True
        outside = np.logical_not(band) & inbox
        b_in += j[i][band & inbox].sum()
        c_in += (band & inbox).sum()
        b_out += j[i][outside].sum()
        c_out += outside.sum()
    print(f"{DET} {name:7s} flagged groups per pixel in box: band {b_in / max(c_in, 1):.3f} (pixels {int(c_in)}), "
          f"outside band {b_out / c_out:.3f}")
