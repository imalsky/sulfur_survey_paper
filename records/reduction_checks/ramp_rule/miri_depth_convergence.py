"""Is the WASP-39b MIRI channel depth converged where r0 and r1 are not? One table per grid from the channel tables of
the ramp-rule runs (channels.py output): rp's chain/tau and tau in steps at 6k (A: lsq_first True, r1 U(1, 100),
50 walkers), 12k (round 1: lsq_first False, r1 U(1, 500), 50 walkers, science grid only) and 34k (B: as A with 128
walkers, eight channels per grid); the median rp with and without the far walkers, in sigma; the rp change from
6k (A) to 34k (B), in sigma and against the Monte Carlo error of the pair.

usage: miri_depth_convergence.py ANALYSIS_DIR OUT_CSV
"""

import os
import sys

import numpy as np
import pandas as pd

KEPT = {"6k": 4000, "12k": 10000, "34k": 24000}
FILES = {
    ("sci", "6k"): "r3_miri_sci_channels.csv",
    ("sci", "12k"): "t3_sci12k_channels.csv",
    ("sci", "34k"): "r3b_miri_sci_channels.csv",
    ("pub", "6k"): "r3_miri_pub_channels.csv",
    ("pub", "34k"): "r3b_miri_pub_channels.csv",
}

rows = []
for grid in ("sci", "pub"):
    runs = {k: pd.read_csv(os.path.join(sys.argv[1], f)).set_index("ch") for (g, k), f in FILES.items() if g == grid}
    for ch in runs["6k"].index:
        row = {
            "grid": grid,
            "ch": ch,
            "r0_over_err_6k": runs["6k"].loc[ch, "r0_over_err"],
            "cot_r0_6k": runs["6k"].loc[ch, "cot_r0"],
            "cot_r1_6k": runs["6k"].loc[ch, "cot_r1"],
        }
        for k, t in runs.items():
            if ch in t.index:
                r = t.loc[ch]
                row[f"cot_rp_{k}"], row[f"tau_rp_{k}"] = r["cot_rp"], KEPT[k] / r["cot_rp"]
                row[f"driver_cot_{k}"], row[f"far_{k}"] = r["driver_cot"], r["n_far_walkers"]
                # channels.py writes rp_without_far only where a walker is far; none far means no change
                free = r.get("rp_without_far", np.nan)
                row[f"rp_minus_without_far_sigma_{k}"] = 0.0 if np.isnan(free) else (r["rp"] - free) / r["rp_err"]
        if ch in runs["34k"].index:
            a, b = runs["6k"].loc[ch], runs["34k"].loc[ch]
            row["rp_change_6k_to_34k_sigma"] = (b["rp"] - a["rp"]) / a["rp_err"]
            row["mc_pair_sigma"] = np.hypot(a["rp_mcse_sigma"], b["rp_mcse_sigma"])
        rows.append(row)
out = pd.DataFrame(rows)
out.to_csv(sys.argv[2], index=False)
pd.set_option("display.width", 250)
cols = [
    "grid",
    "ch",
    "r0_over_err_6k",
    "cot_r0_6k",
    "cot_r1_6k",
    "cot_rp_6k",
    "tau_rp_6k",
    "cot_rp_12k",
    "tau_rp_12k",
    "cot_rp_34k",
    "tau_rp_34k",
    "rp_minus_without_far_sigma_6k",
    "rp_minus_without_far_sigma_34k",
    "rp_change_6k_to_34k_sigma",
    "mc_pair_sigma",
]
print(out[[c for c in cols if c in out]].round(2).to_string(index=False))
