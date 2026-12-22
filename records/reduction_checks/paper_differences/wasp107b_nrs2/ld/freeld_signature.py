"""WASP-107b G395H: does Sing et al.'s spectrum carry the signature of per-channel free limb darkening?
For each detector, from the existing least-squares refits of our pub light curves (records/.../g395h_slope/logs:
case_base = production LD fixed, case_ld_free = q1, q2 free in 0-1 per channel, case_theirs_mu00 = their stated
fixed recipe): slope against Sing (bar, production errors held), depth-error ratios, and the bin-to-bin correlation
of each set with Sing after removing a 15-bin running median from both (the small-scale pattern that shared photon
noise and shared degeneracies imprint).  usage: freeld_signature.py   (writes freeld_signature.log)"""
import sys
import numpy as np, pandas as pd
from scipy.ndimage import median_filter
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl
out = open("freeld_signature.log", "w")
def say(s): print(s); print(s, file=out, flush=True)
def hp(x): return x - median_filter(x, size=15, mode="nearest")
for det in ("nrs1", "nrs2"):
    prod = fl.production(det); dp, ep = fl.reference(det, prod); w = prod.wave.to_numpy(); e = prod.e.to_numpy()
    say(f"== {det}: {len(w)} bins; production bar error / Sing error, median {np.median(e/ep):.3f}")
    sets = {k: pd.read_csv(f"{fl.LOGS}/case_{k}_{det}.csv").sort_values("ch") for k in ("base", "ld_free", "theirs_mu00")}
    for k, c in sets.items():
        d = c.d.to_numpy(); de = 2 * c.rp.to_numpy() * c.rp_err.to_numpy() * 1e6
        s = fl.bar(w, d, e, dp, ep)
        r = np.corrcoef(hp(d), hp(dp))[0, 1]
        say(f"  {k:12s}: slope vs Sing {s['slope']:+6.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}); lsq depth error / Sing error median {np.median(de/ep):.3f}; "
            f"high-pass corr with Sing {r:.3f}; rms(ours - Sing - offset) {np.std(s['diff']):.1f} ppm")
    b = sets["base"]; f = sets["ld_free"]
    say(f"  free / fixed lsq depth error, median {np.median(f.rp_err.to_numpy()/b.rp_err.to_numpy()):.3f}; high-pass corr free vs fixed {np.corrcoef(hp(f.d.to_numpy()), hp(b.d.to_numpy()))[0,1]:.3f}")
    # does Sing correlate with the free-minus-fixed pattern (the part free LD adds)?
    dlt = hp(f.d.to_numpy() - b.d.to_numpy())
    resid = hp(dp - b.d.to_numpy())
    say(f"  corr(Sing - fixed, free - fixed), high-pass: {np.corrcoef(resid, dlt)[0,1]:.3f}; regression coefficient {np.polyfit(dlt, resid, 1)[0]:.3f}")
