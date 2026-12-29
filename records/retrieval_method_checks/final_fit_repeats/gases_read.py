"""Largest change of HD 189733b's depths when H2S or SO2 is left out, over the 64 rows of gases.py. python <this file> OUT_DIR"""
import sys
from pathlib import Path

import numpy as np

out = Path(sys.argv[1])
full = np.load(out / "none.npz")
sigma = 1e6 * np.load("output/survey/hd189733b_all_nautilus/observations.npz")["sigma"]
print(f"saved spectra minus new: at most {1e6 * np.abs(full['mu'] - full['saved']).max():.1e} ppm")
for gas in ("H2S", "SO2"):
    change = 1e6 * (full["mu"] - np.load(out / f"{gas}.npz")["mu"])
    middle = np.median(change, 0)
    i = np.abs(middle).argmax()
    lo, hi = np.percentile(change[:, i], (16, 84))
    print(f"{gas}: {middle[i]:.0f} [{lo:.0f}, {hi:.0f}] ppm at {full['wl'][i]:.2f} um, {middle[i] / sigma[i]:.1f} bin errors ({sigma[i]:.0f} ppm)")
