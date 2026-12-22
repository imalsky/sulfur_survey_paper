"""Covariances for the reweighting: every version per detector, in depth^2, on the survey's bins -> reweight/versions.npz."""
import numpy as np

import lib
from coverage import SLOW_MIN

OUT = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/reweight/versions.npz"
SLOPES = {"none": 0.0, "low": 0.5, "central": 1.0, "high": 2.0}  # times the slow slope noise the fake dips show
save = {}
for g in lib.VISITS:
    d = lib.load(g)
    tab, row = lib.survey_table(g, d.lo, d.hi)
    use = np.flatnonzero(row >= 0)
    for k in ("lo", "hi", "wl", "F", "ld", "sd_white"):
        setattr(d, k, getattr(d, k)[use])
    tab = tab.iloc[row[use]]
    rp = tab["rp/rs"].values
    q = rp * (tab["rp/rs_err_low"] + tab["rp/rs_err_hih"]).values
    lib.linear_fits(d, rp**2)
    truth, res = lib.ramp_truth(d)
    rng = np.random.default_rng(20261222)
    fast = np.cov(lib.bootstrap(d, truth, res, d.sd_white, 0.0, 20000, rng).T)
    slow = lib.SlowSlope(d, truth, q, SLOW_MIN, rng)
    size2 = slow.size2(res, np.cov(res))
    reg = lib.regularised(np.cov(lib.bootstrap(d, truth, res, d.sd_white, 5, 20000, rng).T), fast, "fast0.5")
    save[f"{g}_wl"], save[f"{g}_quoted"] = d.wl, q
    h = lib.slope_filter(d.wl, q)
    for name, f in SLOPES.items():
        C = slow.widen(reg, fast, q, f**2 * size2) if f else reg
        save[f"{g}_{name}"] = C
        print(g, name, f"slow slope on depths {f * np.sqrt(size2 * slow.response) * 1e6:.0f} ppm/um, slope error {np.sqrt(h @ C @ h) * 1e6:.0f}, smallest eigenvalue of the correlation {np.linalg.eigvalsh(lib.corr(C))[0]:.3f}")
np.savez(OUT, **save)
