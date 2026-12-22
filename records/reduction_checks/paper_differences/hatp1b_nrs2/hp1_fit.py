"""Least-squares refit of a HAT-P-1b NRS2 pub-grid Stage 4 light-curve file (production model: our orbit, the
file's own Stage 4 limb darkening fixed, c0 + c1), and its slope against Ashtari et al.'s Eureka!, FIREFLy and Tswift
spectra with the production bar errors held (fitlib.bar_slope, as records/.../nrs2_slope/s0_base.py).

usage: hp1_fit.py LABEL LCFILE    (appends one line to logs/hp1_fits.csv and writes logs/hp1_depths_<LABEL>.csv)
"""

import sys

import numpy as np
import pandas as pd

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs"
label, path = sys.argv[1], sys.argv[2]
fl.lcfile = lambda det="nrs2": path
lc = fl.load()
prod = fl.production()
assert len(lc["wave_low"]) == len(prod), "channel count differs from production"
assert np.allclose(0.5 * (lc["wave_low"] + lc["wave_hi"]), prod.wave, atol=1e-4), "bins differ"
d = []
for ch in range(len(prod)):
    v = fl.Fitter(lc, ch, lc["ld_quad"][ch]).fit()
    d.append((v["rp"] ** 2 * 1e6, 2 * v["rp"] * v["rp_err"] * 1e6))
d = np.array(d)
w = prod.wave.to_numpy()
pd.DataFrame({"wave": w, "depth": d[:, 0], "err_lsq": d[:, 1], "err_prod": prod.e}).to_csv(
    f"{OUT}/hp1_depths_{label}.csv", index=False
)
row = {"label": label, "file": path}
for col in ("EurTD", "FireTD", "TswTD"):
    _, dp, ep = fl.reference("NRS2", col)
    s = fl.bar_slope(w, d[:, 0], prod.e.to_numpy(), dp, ep)
    row[f"slope_{col}"], row[f"err_{col}"], row[f"nsig_{col}"] = s["slope"], s["slope_err_scaled"], s["n_sigma"]
print(
    f"{label}: vs Eureka! {row['slope_EurTD']:+.1f} +- {row['err_EurTD']:.1f} ({row['nsig_EurTD']:.2f}); "
    f"vs FIREFLy {row['slope_FireTD']:+.1f} ({row['nsig_FireTD']:.2f}); vs Tswift {row['slope_TswTD']:+.1f} "
    f"({row['nsig_TswTD']:.2f}); median err_lsq/err_prod {np.median(d[:, 1] / prod.e):.3f}"
)
f = f"{OUT}/hp1_fits.csv"
try:
    old = pd.read_csv(f)
    old = old[old.label != label]
except FileNotFoundError:
    old = pd.DataFrame()
pd.concat([old, pd.DataFrame([row])]).to_csv(f, index=False)
