"""Print one published bin's fitted depth in a reduction. usage: one_published_bin.py PLANET_DIR DET BIN_LOW_UM"""

import glob
import sys

import numpy as np
import pandas as pd

root, det, low = sys.argv[1], sys.argv[2], float(sys.argv[3])
edges = np.loadtxt(f"{root}/{det}/bins_pub.txt")
k = int(np.argmin(np.abs(edges[:, 0] - low)))
found = [
    f
    for f in glob.glob(f"{root}/{det}/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv")
    if int(f.rsplit("_ch", 1)[1].split(".")[0].split("_")[0]) == k
]
t = pd.read_csv(sorted(found)[-1]).set_index("Parameter")
rp = float(t.loc["rp", "50th"])
err = 0.5 * (float(t.loc["rp", "84th"]) - float(t.loc["rp", "16th"]))
print(
    f"bin {edges[k, 0]:.4f}-{edges[k, 1]:.4f} um: {rp**2 * 1e6:.0f} +- {2 * rp * err * 1e6:.0f} ppm "
    f"({len(found)} fit file)"
)
