"""Overlay of the digitised markers on the figure (green ring: clear, magenta: ambiguous) and the pixel bookkeeping
of the rendered model against the image dark mask. usage: overlay.py X0 Y0 X1 Y1 OUT.png"""
import json
import sys

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/ld_fig"
c = json.load(open(H + "/calib.json"))
d = pd.read_csv(H + "/digitised.csv")
im = Image.open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/arxiv_src/e6.jpg").convert("RGB")
x0, y0, x1, y1 = map(int, sys.argv[1:5])
S = 4
im = im.crop((x0, y0, x1, y1)).resize(((x1 - x0) * S, (y1 - y0) * S), Image.NEAREST)
dr = ImageDraw.Draw(im)
for _, r in d.iterrows():
    x = (c["x_px_per_um"] * r.wave + c["x0"] - x0) * S
    for q, (s, o) in (("q1", c["ya"]), ("q2", c["yb"])):
        y = (s * r[q] + o - y0) * S
        col = (255, 0, 255) if r[q + "_amb"] else (0, 220, 0)
        dr.ellipse([x - 5.2 * S, y - 5.2 * S, x + 5.2 * S, y + 5.2 * S], outline=col, width=2)
        dr.ellipse([x - 2, y - 2, x + 2, y + 2], fill=col)
im.save(sys.argv[5])
