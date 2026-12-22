"""HAT-P-1b NRS2: the step at 4.65 um and the bin-level (high-pass) correlation of the MAST x1dints depths against
each published column and ours (production Stage 3 binned, wshift.py delta 0)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

x = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/logs/x1d_depths_hp1_nrs2.csv")
W, d = x.wave.to_numpy(), x.depth.to_numpy()
o = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/wshift/wshift_depths.csv")
o.columns = ["delta", "wave", "d", "e"]
o = o[o.delta == 0]
assert np.allclose(o.wave, W, atol=1e-5)
ours = o.d.to_numpy()
up = W > 4.65
down = np.logical_not(up)


def st(y):
    return y[up].mean() - y[down].mean()


def hp(y, n=15):
    return y - pd.Series(y).rolling(n, center=True, min_periods=1).median().to_numpy()


lines = []
for c in ["EurTD", "TswTD", "FireTD"]:
    _, dp, _ = fl.reference("NRS2", c)
    lines.append(f"{c}: x1d minus {c} step {st(d - dp):+.1f} ppm; {c} minus ours step {st(dp - ours):+.1f}; "
                 f"high-pass corr x1d,{c} {np.corrcoef(hp(d), hp(dp))[0, 1]:.3f}")
lines.append(f"x1d minus ours step {st(d - ours):+.1f} ppm; high-pass corr x1d,ours {np.corrcoef(hp(d), hp(ours))[0, 1]:.3f}")
out = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/logs/x1d_step.log"
with open(out + ".tmp", "w") as f:
    f.write("\n".join(lines) + "\n")
os.replace(out + ".tmp", out)
print("\n".join(lines))
