"""Smallest cosmic-ray hit that the jump step's sigma clipping across integrations can flag.

The step clips each pixel's group differences across the N integrations of one file, about the median, with the
standard deviation of the same N values, which holds the hit itself. For one hit of size A on noise s the ratio is
A / sqrt(s^2 + A^2 (N - 1) / N^2), which never passes N / sqrt(N - 1). So a hit is flagged only above
A / s = T / sqrt(1 - T^2 (N - 1) / N^2), and never when T^2 (N - 1) >= N^2.
Checked here against astropy's sigma_clip, called as stcal calls it.
"""

import numpy as np
from astropy import stats

rng = np.random.default_rng(1)
print("threshold  N    analytic limit (A/s)   smallest hit flagged by sigma_clip (A/s)")
for threshold, nints in (
    (15, 165),
    (15, 225),
    (15, 230),
    (15, 260),
    (10, 165),
    (10, 225),
    (10, 230),
    (10, 260),
    (4, 225),
    (4, 230),
):
    arg = 1 - threshold**2 * (nints - 1) / nints**2
    limit = threshold / np.sqrt(arg) if arg > 0 else np.inf
    found = np.inf
    for size in np.geomspace(3, 3000, 400):
        diffs = rng.normal(0, 1, (nints, 200))
        diffs[nints // 2] += size
        clipped = stats.sigma_clip(diffs, sigma=threshold, axis=0, masked=True)
        if clipped.mask[nints // 2].mean() > 0.5:
            found = size
            break
    print(f"{threshold:9d} {nints:4d} {limit:22.1f} {found:22.1f}")
