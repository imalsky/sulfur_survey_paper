"""Step 7: shape of ours - Zhang and Fu - Zhang against wavelength and against the per-column flux level."""

import glob
from pathlib import Path

import numpy as np
import pandas as pd
from astraeus.xarrayIO import readXR

HERE = Path(__file__).resolve().parent
b = pd.read_csv(HERE / "logs" / "s1_baseline.csv")
fu = pd.read_csv(HERE / "logs" / "s5_fu.csv")
s = readXR(
    glob.glob(f"{HERE.parents[3]}/data/inhouse_reductions/HD189733b_F444W/nrcalong/Stage4_pub/*/*/*SpecData.h5")[0]
)
w = s.wave_1d.values
spec = np.nanmedian(s.optspec.values, axis=0)
fl = np.array([np.nanmedian(spec[(w >= a) & (w < a + 0.05)]) for a in b.wave - 0.025])
sigma = b.sigma_bar.values
ww = 1 / sigma**2
diff = b.d_emcee - b.d_pub
diff = diff - np.sum(ww * diff) / np.sum(ww)
dfz = fu.d_fu_rebinned - b.d_pub
dfz = dfz - np.sum(ww * dfz) / np.sum(ww)
pd.set_option("display.width", 200)
print(
    pd.DataFrame(
        {
            "wave": b.wave,
            "e_per_col_per_int": fl.round(0),
            "ours-Z": diff.round(1),
            "Fu-Z": dfz.round(1),
            "ours-Fu": (diff - dfz).round(1),
            "sigma_bar": sigma.round(1),
        }
    ).to_string()
)
x = b.wave - b.wave.mean()
for name, y in (("ours-Z", diff), ("Fu-Z", dfz), ("ours-Fu", diff - dfz)):
    for reg, X in (("linear in wavelength", x), ("linear in column flux", fl - fl.mean())):
        c = np.polyfit(X, y, 1, w=1 / sigma)
        r = y - np.polyval(c, X)
        print(
            f"{name:8s} {reg:22s} coef {c[0]:+.4g}, chi2/dof about it {np.sum((r / sigma) ** 2) / 19:.3f}; "
            f"before {np.sum((y / sigma) ** 2) / 20:.3f}"
        )
