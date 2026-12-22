"""Paired difference of two depth sets on the same bins: slope of (A - B) against wavelength with its error from the
difference's own residual scatter (the two share photon noise), the slope of (Eureka! - B) for scale, and the
step at 4.65 um (mean above minus mean below, offset removed).

usage: paired.py A_CSV B_CSV [REF]   (REF: HAT-P-1b Ashtari Eureka! reference column 'EurTD' to also print A vs ref)
"""

import sys

import numpy as np
import pandas as pd

a, b = pd.read_csv(sys.argv[1]), pd.read_csv(sys.argv[2])
assert np.allclose(a.wave, b.wave)
w, y = a.wave.to_numpy(), (a.depth - b.depth).to_numpy()
coef = np.polyfit(w - w.mean(), y, 1)
r = y - np.polyval(coef, w - w.mean())
se = np.std(r, ddof=2) / np.sqrt(np.sum((w - w.mean()) ** 2))
hi = w > 4.65
step = y[hi].mean() - y[~hi].mean()
step_e = np.std(r, ddof=2) * np.sqrt(1 / hi.sum() + 1 / (~hi).sum())
print(f"{sys.argv[1].split('/')[-1]} minus {sys.argv[2].split('/')[-1]}: slope {coef[0]:+.1f} +- {se:.1f} ppm/um, "
      f"mean {y.mean():+.1f}, rms {np.std(y):.1f}, step at 4.65 um {step:+.1f} +- {step_e:.1f} ppm")
