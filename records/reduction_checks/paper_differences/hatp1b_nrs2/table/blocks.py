"""HAT-P-1b NRS2 table forensics: is the Eureka! column red of 4.65 um a different block (stitched from another
reduction or shifted)? Bin-level (high-pass) correlation of each published column with ours and with the MAST x1dints,
blue and red of 4.65 um separately; and the best bin shift of each half alone (rms of the difference after a line)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

o = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/wshift/wshift_depths.csv")
o.columns = ["delta", "wave", "d", "e"]
o = o[o.delta == 0]
W, ours = o.wave.to_numpy(), o.d.to_numpy()
x1 = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/logs/x1d_depths_hp1_nrs2.csv").depth.to_numpy()


def hp(y, n=9):
    return y - pd.Series(y).rolling(n, center=True, min_periods=1).median().to_numpy()


def rms_shift(a, b, k):
    if k > 0:
        a, b = a[k:], b[:-k]
    elif k < 0:
        a, b = a[:k], b[-k:]
    y = a - b
    x = np.arange(len(y))
    return np.std(y - np.polyval(np.polyfit(x, y, 1), x))


lines = []
red = W > 4.65
for c in ["EurTD", "TswTD", "FireTD"]:
    _, dp, _ = fl.reference("NRS2", c)
    for name, sel in (("blue", np.logical_not(red)), ("red", red)):
        cO = np.corrcoef(hp(dp[sel]), hp(ours[sel]))[0, 1]
        cX = np.corrcoef(hp(dp[sel]), hp(x1[sel]))[0, 1]
        sh = {k: rms_shift(dp[sel], ours[sel], k) for k in (-2, -1, 0, 1, 2)}
        best = min(sh, key=sh.get)
        lines.append(f"{c} {name} ({sel.sum()} bins): high-pass corr with ours {cO:.3f}, with x1d {cX:.3f}; "
                     f"rms vs ours at shift -2..2 " + " ".join(f"{sh[k]:.0f}" for k in sh) + f" (best {best:+d})")
for name, sel in (("blue", np.logical_not(red)), ("red", red)):
    lines.append(f"x1d {name}: high-pass corr with ours {np.corrcoef(hp(x1[sel]), hp(ours[sel]))[0, 1]:.3f}")
out = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/table/blocks.log"
with open(out + ".tmp", "w") as f:
    f.write("\n".join(lines) + "\n")
os.replace(out + ".tmp", out)
print("\n".join(lines))
