"""Least-squares depth change per pub bin (1e-8, converged) from freeing the ramp rate per channel: ownfit_r1 minus the run."""

import glob
import re
import sys

import numpy as np
import pandas as pd

runs = {"run": sys.argv[1], "r1 free": sys.argv[2]}
d = {}
for name, top in runs.items():
    out = {}
    for f in glob.glob(f"{top}/mirimage/Stage5_pub/chunk*/S5_*/*/S5_emcee_lsq_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        rp = [i for i in t.index if i.startswith("rp")][0]
        out[int(re.search(r"ch(\d+)", f).group(1))] = t.loc[rp, "Mean"] ** 2 * 1e6
    d[name] = np.array([out[k] for k in sorted(out)])
w = np.loadtxt(f"{runs['run']}/mirimage/bins_pub.txt").mean(axis=1)
diff = d["r1 free"] - d["run"]
slope = np.polyfit(w - w.mean(), diff, 1)[0]
for x, a in zip(w, diff):
    print(f"{x:.3f} um  {a:+7.1f} ppm")
print(
    f"20 bins: mean {diff.mean():+.1f}, rms {diff.std():.1f}, slope {slope:+.1f} ppm/um; "
    f"14 bins below 9 um: mean {diff[:14].mean():+.1f}, slope {np.polyfit(w[:14] - w[:14].mean(), diff[:14], 1)[0]:+.1f} ppm/um"
)
