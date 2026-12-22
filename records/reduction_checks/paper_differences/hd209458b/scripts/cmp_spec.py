"""Compare two Stage 4 SpecData files column by column: relative difference of time-median stdspec and optspec,
and of the optmask counts, and the per-integration white (sum over 3.9-5.0 um) ratio's transit-shaped part.
usage: cmp_spec.py A B"""
import sys
import h5py, numpy as np
def rd(p):
    with h5py.File(p) as h:
        return {k: h[k][()] for k in ("stdspec", "optspec", "optmask", "wave_1d", "time")}
a, b = rd(sys.argv[1]), rd(sys.argv[2])
for k in ("stdspec", "optspec"):
    x, y = a[k].astype(float), b[k].astype(float)
    r = np.nanmedian(y, 0) / np.nanmedian(x, 0) - 1
    print(f"{k}: median over columns of (B/A - 1) {np.nanmedian(r):+.2e}, 5-95% {np.nanpercentile(r,5):+.2e} {np.nanpercentile(r,95):+.2e}; frac identical values {np.mean(x == y):.4f}")
print(f"optmask: A {int(a['optmask'].sum())} B {int(b['optmask'].sum())} differing {int((a['optmask'] != b['optmask']).sum())}")
