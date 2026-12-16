"""TOI-1130b: the pass bar with the published errors as tabulated, and scaled by the error
inflation the published retrieval needed.

Barat et al. 2026 (arXiv 2605.02036) report a reduced chi-square of 1.9 for their retrieval on the
tabulated errors and 1.01 once an error-inflation term is fitted, so that term is near sqrt(1.9).
Also prints this reduction's errors without its fitted multiplier, against the tabulated errors.

usage: jitter_bar.py REDUCTION_DIR PUBLISHED_NRS1_CSV PUBLISHED_NRS2_CSV
"""

import glob
import sys

import numpy as np
import pandas as pd

PUBLISHED_REDUCED_CHI2 = 1.9
reduction = sys.argv[1]
for det, pub_file in zip(("nrs1", "nrs2"), sys.argv[2:4]):
    edges = np.atleast_2d(np.loadtxt(f"{reduction}/{det}/bins_pub.txt"))
    rows = []
    for f in glob.glob(f"{reduction}/{det}/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        rp = t.loc["rp", "50th"]
        rows.append(
            (
                int(f.rsplit("_ch", 1)[1].split(".")[0]),
                rp**2,
                rp * (t.loc["rp", "84th"] - t.loc["rp", "16th"]),
                t.loc["scatter_mult", "50th"],
            )
        )
    ch, d_ours, e_ours, mult = np.array(sorted(rows)).T
    pub = pd.read_csv(pub_file)
    idx = [int(np.flatnonzero(np.abs(pub["wave_low"] - lo) < 1e-5)[0]) for lo in edges[:, 0]]
    rp_pub = pub["rp/rs"].to_numpy()[idx]
    d_pub = rp_pub**2
    e_pub = rp_pub * (pub["rp/rs_err_low"] + pub["rp/rs_err_hih"]).to_numpy()[idx]
    print(
        f"{det}: our errors without the fitted multiplier over the tabulated errors: "
        f"median {np.median(e_ours / mult / e_pub):.2f}"
    )
    for label, scale in (("as tabulated", 1.0), (f"x sqrt({PUBLISHED_REDUCED_CHI2})", np.sqrt(PUBLISHED_REDUCED_CHI2))):
        sigma = np.hypot(e_ours, scale * e_pub)
        offset = np.sum((d_ours - d_pub) / sigma**2) / np.sum(1 / sigma**2)
        resid = (d_ours - offset - d_pub) / sigma
        print(
            f"  published errors {label}: median |resid| {np.median(np.abs(resid)):.2f} sigma, beyond 2 sigma "
            f"{np.mean(np.abs(resid) > 2):.3f}, error ratio {np.median(e_ours / (scale * e_pub)):.2f}"
        )
