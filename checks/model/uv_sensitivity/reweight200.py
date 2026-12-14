"""Reweight HD 189733b's posterior to the Moses et al. 2011 UV file from the 200 rows re-solved cold.

The rows are a seed-0 weighted draw from the run's posterior (out/moses_*.npz: rows 0-47, out/moses200_*.npz: rows
48-199), so each carries equal weight; its importance weight under the new UV is exp(logL - logL_run). A shift is the
reweighted mean minus the draw's mean, in units of the run's weighted posterior standard deviation.
"""

import glob
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUN = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/output/survey_reports/hd189733b_all_nautilus")

files = sorted(glob.glob(str(HERE / "out/moses_*.npz"))) + sorted(glob.glob(str(HERE / "out/moses200_*.npz")))
parts = [np.load(f) for f in files]
row = np.concatenate([p["post_row"] for p in parts])
logl = np.concatenate([p["logL"] for p in parts])
logl_run = np.concatenate([p["logL_run"] for p in parts])
ok = np.concatenate([p["ok"] for p in parts]).astype(bool)

post = np.load(RUN / "nautilus_posterior.npz")
names = [str(n) for n in post["param_names"]]
theta = post["theta"]
w_run = np.exp(post["log_w"] - post["log_w"].max())
w_run /= w_run.sum()
mean_run = w_run @ theta
sd_run = np.sqrt(w_run @ (theta - mean_run) ** 2)

print(f"rows {len(row)}, unique {len(np.unique(row))}, certified {ok.sum()}")
d = (logl - logl_run)[ok]
print(f"log L change: median {np.median(d):+.3f}, range {d.min():+.2f} to {d.max():+.2f}")
th = theta[row[ok]]
iw = np.exp(d - d.max())
iw /= iw.sum()
print(f"n_eff {1.0 / np.sum(iw**2):.1f} of {ok.sum()}")
base = th.mean(axis=0)
new = iw @ th
for j, n in enumerate(names):
    print(f"{n:22s} shift {(new[j] - base[j]) / sd_run[j]:+.3f} sigma")
