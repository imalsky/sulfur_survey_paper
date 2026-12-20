"""Depth effects of the r1 treatments on the WASP-39b MIRI science channels, against test 3 and the committed spectrum."""

import numpy as np
import pandas as pd

base = pd.read_csv("t3_sci_channels.csv").set_index("ch")
com = pd.read_csv(
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ramp_rule/data/WASP-39b_MIRI_LRS/"
    "spectrum_committed/MIRI_LRS_MIRIMAGE_R100.csv"
)
com_rp = com["rp/rs"].to_numpy()
com_err = 0.5 * (com["rp/rs_err_low"] + com["rp/rs_err_hih"]).to_numpy()
s = (base.rp.to_numpy() - com_rp) / com_err
print("t3 (r1 free U[1,500], lsq False) - committed (r1 fixed, lsq True), per bin in sigma:", np.round(s, 2).tolist())
print(
    f"  mean {s.mean():+.3f}; depth shift {np.round((base.rp.to_numpy() ** 2 - com_rp**2) * 1e6).astype(int).tolist()} ppm;"
    f" error ratio t3/committed median {np.median(base.rp_err.to_numpy() / com_err):.3f}"
)
for f, lab in (
    ("t3_sci12k_channels.csv", "12k U[1,500]"),
    ("t5a_sci_channels.csv", "U[5,500]"),
    ("t5b_sci_channels.csv", "N(30.8,11.5)"),
):
    d = pd.read_csv(f).set_index("ch")
    s = (d.rp - base.rp) / base.rp_err
    dep = (d.rp**2 - base.rp**2) * 1e6
    r = d.rp_err / base.rp_err
    print(
        f"{lab:14s} - t3: shift/sigma mean {s.mean():+.3f} rms {np.sqrt((s**2).mean()):.3f} max {s.abs().max():.2f} "
        f"(ch {int(s.abs().idxmax())}); depth shift rms {np.sqrt((dep**2).mean()):.1f} ppm, max {dep.abs().max():.0f} ppm;"
        f" error ratio median {r.median():.3f} (range {r.min():.3f}-{r.max():.3f})"
    )
    print("     per bin shift/sigma:", np.round(s.to_numpy(), 2).tolist())
    print("     per bin error ratio:", np.round(r.to_numpy(), 2).tolist())
