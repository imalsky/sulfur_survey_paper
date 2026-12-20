"""Look at the Stage 4 white light curve of WASP-107b MIRI near the start."""

import sys
import h5py
import numpy as np

f = h5py.File(sys.argv[1], "r")
print(list(f.keys()))
t = np.asarray(f["time"][:], float)
fl = np.asarray(f["flux_white"][:], float)
er = np.asarray(f["err_white"][:], float)
dt = np.diff(t) * 86400
print("n", t.size, "t0", t[0], "t1", t[-1], "span h", (t[-1] - t[0]) * 24)
print("cadence s median", np.median(dt), "min", dt.min(), "max", dt.max())
for n in (9, 23, 250, 744, 800):
    print(f"integration {n} starts {(t[n] - t[0]) * 86400:.1f} s = {(t[n] - t[0]) * 24:.3f} h after first")
mask = np.ma.getmaskarray(np.ma.masked_invalid(fl))
print("nan", mask.sum())
# Mid-transit from ephemeris
P, T0 = 5.7214875, 2457584.329899 - 2400000.5
tc = T0 + np.round((np.mean(t) - T0) / P) * P
t14 = 2.73864 / 24
print("predicted mid", tc, "ingress at", (tc - t14 / 2 - t[0]) * 24, "h; egress at", (tc + t14 / 2 - t[0]) * 24, "h")
# Binned out-of-transit flux, first 2 h, in 25-integration bins
norm = np.nanmedian(fl[(t > tc + t14 / 2 + 0.02)])
oot = t < tc - t14 / 2
edges = np.arange(0, 1200, 25)
print("bin(int)  t(h)  flux/postnorm-1 (ppm)")
for a in edges:
    b = a + 25
    print(f"{a:5d} {(np.mean(t[a:b]) - t[0]) * 24:6.3f} {1e6 * (np.nanmedian(fl[a:b]) / norm - 1):9.0f}")
print("median point err ppm", 1e6 * np.nanmedian(er / fl))
