"""Time a transit from pipeline x1dints: white flux per integration, then a box search of the dip.

usage: time_transit.py T14_HOURS FILE [FILE ...]
Prints the mid-time (BMJD_TDB, the INT_TIMES column) and depth of the deepest box of length T14 x 0.8
(a rough start value only).
"""

import sys

import numpy as np
from astropy.io import fits

t14 = float(sys.argv[1]) / 24.0
times, flux = [], []
for f in sys.argv[2:]:
    with fits.open(f) as h:
        tmid = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
        spec = np.asarray(h["EXTRACT1D"].data["FLUX"], dtype=np.float64)
        n0 = int(h[0].header["INTSTART"])
    good = np.all(np.isfinite(spec), axis=0) & (np.median(spec, axis=0) > 0)
    times.append(tmid[n0 - 1 : n0 - 1 + len(spec)])
    flux.append(spec[:, good].sum(axis=1))
t = np.concatenate(times)
f = np.concatenate(flux)
order = np.argsort(t)
t, f = t[order], f[order] / np.median(f)
keep = np.abs(f - 1) < 5 * 1.4826 * np.median(np.abs(f - 1))
t, f = t[keep], f[keep]
grid = np.linspace(t.min() + 0.5 * t14, t.max() - 0.5 * t14, 2000)
depth = []
for tc in grid:
    inside = np.abs(t - tc) < 0.4 * t14
    outside = np.abs(t - tc) > 0.6 * t14
    depth.append(np.median(f[outside]) - np.median(f[inside]))
depth = np.asarray(depth)
k = int(np.argmax(depth))
print(f"n_int {t.size}, span {t.min():.5f}-{t.max():.5f} BMJD_TDB")
print(
    f"box-search mid-time {grid[k]:.5f} BMJD_TDB, depth {depth[k] * 1e6:.0f} ppm, "
    f"point scatter {np.std(np.diff(f)) / np.sqrt(2) * 1e6:.0f} ppm"
)
