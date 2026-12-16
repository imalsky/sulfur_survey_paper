"""Size of the unocculted-spot signal on the survey's WASP-107b bins, after a free grey shift per instrument group.

eps from retrieval_framework.stellar (BT-Settl PHOENIX). Residual r = (eps - 1) D minus its error-weighted mean per
group; reports chi2 = sum r^2 / sigma^2 and the largest |r| / sigma, per group, for a few spot cases.
"""

import numpy as np
import pandas as pd
from retrieval_framework import stellar

grid = stellar.load_grid(stellar.grid_path())
LOGG = 4.6  # WASP-107, Piaulet et al. 2021: 4.633
d = "data/survey/w107b/"
groups = {
    "NIRISS": "NIRISS_SOSS_O1.csv",
    "F322W2": "NIRCam_F322W2.csv",
    "F444W": "NIRCam_F444W.csv",
    "MIRI": "MIRI_LRS_Welbanks2024.csv",
}
cases = [
    ("Krishnamurthy+2025 posterior", 0.0474, 4410 - 982, 4410),
    ("f 2%, 500 K cooler", 0.02, 3910, 4410),
    ("f 4%, 500 K cooler", 0.04, 3910, 4410),
]
for name, f, th, tp in cases:
    print(f"\n{name}: f_het {f}, T_het {th} K, T_phot {tp} K")
    tot = 0.0
    for g, fn in groups.items():
        t = pd.read_csv(d + fn)
        t = t[t.wave >= 1.02]
        edges_um = np.concatenate([t.wave_low.values, t.wave_hig.values[-1:]])
        log_s = stellar.band_log_flux(grid, 1e4 / edges_um, LOGG)
        Tg = grid.teff_k

        def ls(T):
            """Return the interpolated log band flux at temperature T (K) on the PHOENIX grid."""
            x = (T - Tg[0]) / (Tg[1] - Tg[0])
            i = int(np.floor(x))
            w = x - i
            return (1 - w) * log_s[i] + w * log_s[i + 1]

        eps = 1.0 / (1.0 - f * (1.0 - np.exp(ls(th) - ls(tp))))
        D = t["rp/rs"].values ** 2
        sig = 2 * t["rp/rs"].values * t["rp/rs_err_low"].values
        r = (eps - 1) * D
        w = 1 / sig**2
        res = r - (w * r).sum() / w.sum()
        c2 = (res**2 * w).sum()
        tot += c2
        print(
            f"  {g:7s} {t.wave.min():.2f}-{t.wave.max():.2f} um  n={len(t):3d}  mean shift {1e6 * np.mean(r):6.0f} ppm"
            f"  chromatic rms {1e6 * np.std(res):5.1f} ppm  median sigma {1e6 * np.median(sig):4.0f} ppm"
            f"  chi2 {c2:7.1f}  max|r|/sigma {np.max(np.abs(res) / sig):4.2f}"
        )
    print(f"  total chi2 after grey shifts: {tot:.1f}")
