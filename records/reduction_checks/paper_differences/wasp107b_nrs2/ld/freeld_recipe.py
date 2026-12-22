"""WASP-107b G395H: their recipe with the limb darkening free per channel (q1, q2 in 0-1): their orbit [E], the
3-integration trim, the spot window masked (production) or the spot template; and our orbit. Same statistics as
freeld_signature.py.  usage: freeld_recipe.py  (writes freeld_recipe.log, case_*.csv here)"""
import sys
import numpy as np, pandas as pd
from scipy.ndimage import median_filter
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl
fl.NPROC = 5
out = open("freeld_recipe.log", "w")
def say(s): print(s); print(s, file=out, flush=True)
def hp(x): return x - median_filter(x, size=15, mode="nearest")
TH = fl.their_orbit()
for det in ("nrs2", "nrs1"):
    lc = fl.load(det); prod = fl.production(det); dp, ep = fl.reference(det, prod); w = prod.wave.to_numpy(); e = prod.e.to_numpy()
    base = pd.read_csv(f"{fl.LOGS}/case_base_{det}.csv").sort_values("ch").d.to_numpy()
    cases = {"free_their_orbit_trim3": dict(orbit=TH, keep=fl.keep_mask(len(lc["t"]), [fl.CLIP_PROD], fl.TRIM), spot=None),
             "free_their_orbit_trim3_spot": dict(orbit=TH, keep=fl.keep_mask(len(lc["t"]), [], fl.TRIM), spot=fl.spot_template(lc, TH)),
             "free_our_orbit_nospotmask": dict(orbit=fl.OURS[det], keep=fl.keep_mask(len(lc["t"]), [], 0), spot=None)}
    for name, c in cases.items():
        r = fl.run_case(det, lc["ld_quad"], c["orbit"], c["keep"], spot=c["spot"], free_q=True, lc=lc)
        r.to_csv(f"case_{name}_{det}.csv", index=False)
        d = r.d.to_numpy(); de = 2 * r.rp.to_numpy() * r.rp_err.to_numpy() * 1e6
        s = fl.bar(w, d, e, dp, ep)
        say(f"{det} {name:30s}: slope vs Sing {s['slope']:+6.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}); err/Sing {np.median(de/ep):.3f}; "
            f"hp corr with Sing {np.corrcoef(hp(d), hp(dp))[0,1]:.3f}; rms diff {np.std(s['diff']):.1f}; "
            f"corr(Sing-fixed, this-fixed) {np.corrcoef(hp(dp-base), hp(d-base))[0,1]:.3f}")
