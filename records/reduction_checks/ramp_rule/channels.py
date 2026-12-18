"""Per-channel diagnostics of a Stage 5 channel run; writes a CSV beside the logs.

usage: channels.py TOPDIR DET VARIANT NWALKERS NKEPT OUT_CSV
"""

import glob
import sys

import emcee
import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline")
from reduce import chain_over_tau  # noqa: E402

top, det, var, nw, nk, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rows = []
for fn in glob.glob(f"{top}/{det}/Stage5_{var}/chunk*/S5_*/*/S5_emcee_samples_ch*.h5"):
    ch_no = int(fn.rsplit("_ch", 1)[1].split(".")[0])
    with h5py.File(fn) as f:
        keys = [k for k in f if k != "sample"]
        flat = np.stack([np.asarray(f[k][:], float) for k in keys], 1)
    ch = flat.reshape(nk, nw, -1)
    tau = emcee.autocorr.integrated_time(ch, tol=0)
    base = [k.split("_ch")[0] if "_ch" in k else k for k in keys]
    med = np.median(flat, 0)
    rs = 0.5 * (np.percentile(flat, 84, 0) - np.percentile(flat, 16, 0))
    z = np.abs(np.median(ch, 0) - med) / rs
    far = np.flatnonzero(z.max(1) > 5)
    seg = np.array_split(np.arange(nk), 8)
    row = {
        "ch": ch_no,
        "driver_cot": chain_over_tau(fn, nw, nk),
        "slowest": base[int(np.argmax(tau))],
        "n_far_walkers": len(far),
    }
    for k, t in zip(base, tau):
        row[f"cot_{k}"] = nk / t
    i_rp = base.index("rp")
    row["rp"] = med[i_rp]
    row["rp_err"] = rs[i_rp]
    row["rp_mcse_sigma"] = float(np.sqrt(tau[i_rp] / (nw * nk)))  # MC error of the mean in posterior sigma
    for k in ("rp", "c0", "r0", "r1"):
        if k in base:
            x = ch[:, :, base.index(k)]
            row[f"drift_{k}"] = (np.median(x[seg[0]]) - np.median(x[seg[-1]])) / rs[base.index(k)]
    if "r1" in base:
        x = ch[:, :, base.index("r1")]
        row["r1_med"] = np.median(x)
        row["r1_p16"], row["r1_p84"] = np.percentile(x, [16, 84])
        low = x < 15
        row["r1lt15_by_eighth"] = " ".join(f"{low[s].mean():.2f}" for s in seg)
        row["r1lt15_all"] = low.mean()
        fw = low.mean(axis=0)  # per walker: share of its kept steps below 15/day
        row["walkers_low_gt90"] = int((fw > 0.9).sum())
        row["walkers_low_lt10"] = int((fw < 0.1).sum())
        row["walkers_low_mid"] = int(((fw >= 0.1) & (fw <= 0.9)).sum())
        row["crossings_per_walker"] = float(np.abs(np.diff(low.astype(int), axis=0)).sum(axis=0).mean())
    if "r0" in base:
        x = ch[:, :, base.index("r0")]
        row["r0_ppm"] = np.median(x) * 1e6
        row["r0_over_err"] = np.median(x) / rs[base.index("r0")]
    if len(far):
        good = np.setdiff1d(np.arange(nw), far)
        sub = ch[:, good, i_rp].ravel()
        row["rp_without_far"] = np.median(sub)
        row["rp_err_without_far"] = 0.5 * (np.percentile(sub, 84) - np.percentile(sub, 16))
    rows.append(row)
df = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
df.to_csv(out, index=False)
pd.set_option("display.width", 250, "display.max_columns", 40)
cols = [
    c
    for c in [
        "ch",
        "driver_cot",
        "slowest",
        "n_far_walkers",
        "r1_med",
        "r1_p16",
        "r1_p84",
        "r1lt15_all",
        "r1lt15_by_eighth",
        "walkers_low_gt90",
        "walkers_low_mid",
        "walkers_low_lt10",
        "crossings_per_walker",
        "r0_ppm",
        "r0_over_err",
        "drift_rp",
        "drift_r0",
        "drift_r1",
        "drift_c0",
    ]
    if c in df
]
print(df[cols].round(3).to_string(index=False))
