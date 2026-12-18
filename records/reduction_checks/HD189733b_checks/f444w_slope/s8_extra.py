"""Step 8: Stagger with mu_min 0 (u1 fixed, u2 free) as a bound on an LD-setting difference; correlation of the
per-bin differences of ours and Fu against Zhang.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib import PAPER, Fitter, bar_slope, fixed_slope, load  # noqa: E402

b = pd.read_csv("s1_baseline.csv")
fu = pd.read_csv("s5_fu.csv")
lc = load()
stag = StellarLimbDarkening(-0.02, 5052, 4.49, "stagger", f"{PAPER}/data/reduction_reference_files/exotic_ld_data")
u = np.array(
    [
        stag.compute_quadratic_ld_coeffs([a * 1e4, c * 1e4], "JWST_NIRCam_F444", mu_min=0.0)
        for a, c in zip(lc["wave_low"], lc["wave_hi"])
    ]
)
d = np.array(
    [Fitter(lc["t"], lc["flux"][i], lc["err"][i], u[i]).fit(fit_u2=True)["rp"] ** 2 * 1e6 for i in range(len(u))]
)
wave, sig = b.wave.to_numpy(), b.sigma_bar.to_numpy()
s = bar_slope(wave, d, b.e_emcee.to_numpy(), b.d_pub.to_numpy(), b.e_pub.to_numpy())
print(
    "Stagger mu_min 0, u1 fixed, u2 free: delta slope %+.2f ppm/um; bar slope %+.1f +- %.1f = %.2f"
    % (fixed_slope(wave, d - b.d_lsq.to_numpy(), sig), s["slope"], s["slope_err_scaled"], s["n_sigma"])
)
w = 1 / sig**2
a1 = b.d_emcee - b.d_pub
a1 -= np.sum(w * a1) / np.sum(w)
a2 = fu.d_fu_rebinned - b.d_pub
a2 -= np.sum(w * a2) / np.sum(w)
x = wave - wave.mean()
r1 = a1 - np.polyval(np.polyfit(x, a1, 1, w=1 / sig), x)
r2 = a2 - np.polyval(np.polyfit(x, a2, 1, w=1 / sig), x)
print(
    "correlation of (ours - Zhang) and (Fu - Zhang): %.2f; after removing each line: %.2f"
    % (np.corrcoef(a1, a2)[0, 1], np.corrcoef(r1, r2)[0, 1])
)
print("rms (ppm): ours-Z %.1f, Fu-Z %.1f, ours-Fu %.1f" % (np.std(a1), np.std(a2), np.std(a1 - a2)))
