"""Unweighted slope and 4.65 um step (the statistic boot.py uses) of each published HAT-P-1b NRS2 column and of the
x1dints minus our production least-squares depths, beside the weighted bar slope."""
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

o = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/wshift/wshift_depths.csv")
o.columns = ["delta", "wave", "d", "e"]
o = o[o.delta == 0]
W, d0, e0 = o.wave.to_numpy(), o.d.to_numpy(), o.e.to_numpy()
x = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/logs/x1d_depths_hp1_nrs2.csv")
cols = {c: fl.reference("NRS2", c)[1:] for c in ("EurTD", "TswTD", "FireTD")}
cols["x1d"] = (x.depth.to_numpy(), x.err.to_numpy())
up = W > 4.65
for k, (dp, ep) in cols.items():
    y = dp - d0
    b = fl.bar_slope(W, dp, ep, d0, e0)
    print(f"{k} minus ours (binned production): unweighted slope {np.polyfit(W - W.mean(), y, 1)[0]:+.1f}, "
          f"weighted bar {b['slope']:+.1f}, step {y[up].mean() - y[np.logical_not(up)].mean():+.1f}")
