"""Headline rows with the ramp rate fixed at the white-light 14.50 per day on both sides (seven baseline channels sit at
the r1 = 5 bound in least squares), to check that the all-at-once verdict does not hang on the bound.

usage: s12_r1fixed.py WORK_DIR   (the folder run_s4.sh wrote into)
"""

from pathlib import Path
import glob
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, ORBIT, PER, R1_WHITE, bar, fit_all, fixed_slope, load  # noqa: E402

work = sys.argv[1]
base = pd.read_csv(f"{LOGS}/s1_baseline.csv")
ld = pd.read_csv(f"{LOGS}/s2_ld.csv")
wave, e0 = base.wave.to_numpy(), base.e_emcee.to_numpy()
dp, ep = base.d_pub.to_numpy(), base.e_pub.to_numpy()
u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()
T0 = ORBIT["t0"]
A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
ORB_Z = {"t0": T0, "a": A_Z, "inc": float(np.degrees(np.arccos(B_Z / A_Z)))}
WIN_Z = (T0 - 0.000519 * PER, T0 + 0.00695 * PER)
lp = glob.glob(f"{work}/pinned/nrcalong/Stage4_pub/S4_*/ap9_bg14/*_LCData.h5")[0]
lc = load()
lpz = load(lp, spot_int=None, spot_time=WIN_Z)
fx = dict(fix_r1=R1_WHITE)
rows = {
    "baseline, r1 fixed": fit_all(lc, fitkw=fx),
    "Stagger u1 fixed, u2 free, r1 fixed": fit_all(lc, u=u_stag, fitkw=dict(fit_u2=True, **fx)),
    "orbit Zhang, r1 fixed": fit_all(lc, orbit=ORB_Z, fitkw=fx),
    "Zhang all, r1 fixed": fit_all(lpz, u=u_stag, orbit=ORB_Z, additive=True, xpos=lpz["xpos"], ypos=lpz["ypos"],
                                   fitkw=dict(fit_u2=True, **fx)),
}
d_ref = rows["baseline, r1 fixed"].depth.to_numpy()
sig = np.hypot(e0, ep)
for name, r in rows.items():
    d = r.depth.to_numpy()
    s = bar(wave, d, e0, dp, ep)
    print(f"{name:40s} change from baseline (r1 fixed) {fixed_slope(wave, d - d_ref, sig):+6.2f} ppm/um; bar slope "
          f"{s['slope']:+6.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}), median {s['med_abs']:.3f}")
