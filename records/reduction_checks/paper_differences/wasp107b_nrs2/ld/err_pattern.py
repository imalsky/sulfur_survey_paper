"""Prediction test: if Sing et al.'s NRS2 depths come from per-channel free limb-darkening fits, the bin-to-bin
pattern of their depth errors relative to a fixed-LD fit should follow the inflation that free LD gives each bin
(large where q is unconstrained, about 1 where q sits on a bound). corr(Sing err / our fixed err, our free err / our
fixed err) per detector, Spearman and Pearson.  usage: err_pattern.py  (writes err_pattern.log)"""
import sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl
out = open("err_pattern.log", "w")
def say(s): print(s); print(s, file=out, flush=True)
for det in ("nrs1", "nrs2"):
    prod = fl.production(det); dp, ep = fl.reference(det, prod)
    b = pd.read_csv(f"{fl.LOGS}/case_base_{det}.csv").sort_values("ch")
    f = pd.read_csv(f"case_free_their_orbit_trim3_{det}.csv").sort_values("ch")
    eb = 2 * b.rp * b.rp_err * 1e6; ef = 2 * f.rp * f.rp_err * 1e6
    x = (ef / eb).to_numpy(); y = (ep / eb).to_numpy()
    q = f[["q1", "q2"]].to_numpy()
    peg = (q[:, 1] < 1e-3) | (q[:, 1] > 1 - 1e-3) | (q[:, 0] < 1e-3)
    free = np.logical_not(peg)
    say(f"{det}: free/fixed error median {np.median(x):.3f} (q on a bound in {peg.sum()} of {len(x)} bins: median {np.median(x[peg]):.3f}, others {np.median(x[free]):.3f}); "
        f"Sing/fixed median {np.median(y):.3f}; Spearman {spearmanr(x, y)[0]:+.3f}, Pearson {np.corrcoef(x, y)[0,1]:+.3f}; "
        f"Sing/fixed in pegged bins {np.median(y[peg]):.3f}, others {np.median(y[free]):.3f}")
