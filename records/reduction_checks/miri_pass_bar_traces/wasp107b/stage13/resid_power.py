"""Summed squared bar residuals (sigma units) per variant, total and about a weighted line in wavelength: did the match
improve, or only change shape? Reads stats13_bins.csv ('own' columns).

usage: python resid_power.py   (prints)
"""

from pathlib import Path

import numpy as np
import pandas as pd

b = pd.read_csv(Path(__file__).resolve().parent / "stats13_bins.csv")
x = b.wave - b.wave.mean()
print("variant          sum r^2   about line   about quadratic")
for c in ["production"] + [c for c in b.columns if c.endswith("_own")]:
    r = b[c].to_numpy()
    lin = r - np.polyval(np.polyfit(x, r, 1), x)
    quad = r - np.polyval(np.polyfit(x, r, 2), x)
    print(f"{c.removesuffix('_own'):16s} {np.sum(r**2):7.1f} {np.sum(lin**2):10.1f} {np.sum(quad**2):12.1f}")
