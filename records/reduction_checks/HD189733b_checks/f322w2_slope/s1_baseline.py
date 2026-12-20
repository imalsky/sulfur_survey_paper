"""Step 1: the pass bar from the Stage 5 emcee medians (compare.json), and the least-squares baseline against it."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, bar, emcee_pub, fit_all, fixed_slope, load, zhang_on  # noqa: E402

lc = load()
print(
    f"kept integrations {lc['t'].size} of {lc['t_all'].size}; first kept {lc['idx'][0]}; "
    f"t {lc['t'][0]:.6f} - {lc['t'][-1]:.6f}"
)
em = emcee_pub()
wave = 0.5 * (lc["wave_low"] + lc["wave_hi"])
d_pub, e_pub = zhang_on(lc["wave_low"])
s = bar(wave, em.depth.to_numpy(), em.depth_err.to_numpy(), d_pub, e_pub)
print("emcee medians vs Zhang:", {k: round(float(v), 3) for k, v in s.items()})
sigma = np.hypot(em.depth_err.to_numpy(), e_pub)

ls = fit_all(lc)
s2 = bar(wave, ls.depth.to_numpy(), em.depth_err.to_numpy(), d_pub, e_pub)
print("LSQ baseline (emcee errors held) vs Zhang:", {k: round(float(v), 3) for k, v in s2.items()})
s3 = bar(wave, ls.depth.to_numpy(), ls.depth_err.to_numpy(), d_pub, e_pub)
print("LSQ baseline (own scaled errors) vs Zhang:", {k: round(float(v), 3) for k, v in s3.items()})
print(
    "slope of LSQ - emcee, fixed weights: %.2f ppm/um; rms %.2f ppm; largest |diff| %.1f ppm"
    % (fixed_slope(wave, ls.depth - em.depth, sigma), np.std(ls.depth - em.depth), np.max(np.abs(ls.depth - em.depth)))
)
print("r1 at bounds (LSQ):", int(np.sum(np.isclose(ls.r1, 5.0) | np.isclose(ls.r1, 100.0))))
tab = pd.DataFrame(
    {
        "wave": wave,
        "wave_low": lc["wave_low"],
        "wave_hi": lc["wave_hi"],
        "d_pub": d_pub,
        "e_pub": e_pub,
        "d_emcee": em.depth,
        "e_emcee": em.depth_err,
        "scatter_mult": em.scatter_mult,
        "d_lsq": ls.depth,
        "e_lsq": ls.depth_err,
        "e_lsq_unscaled": ls.depth_err_unscaled,
        "lsq_minus_emcee": ls.depth - em.depth,
        "r0_lsq": ls.r0,
        "r1_lsq": ls.r1,
        "r0_emcee": em.r0,
        "r1_emcee": em.r1,
        "c1_lsq": ls.c1,
        "c1_emcee": em.c1,
        "redchi": ls.redchi,
        "n": ls.n,
        "sigma_bar": sigma,
    }
)
tab.to_csv(f"{LOGS}/s1_baseline.csv", index=False)
pd.set_option("display.width", 250)
print(tab.round(4).to_string())
