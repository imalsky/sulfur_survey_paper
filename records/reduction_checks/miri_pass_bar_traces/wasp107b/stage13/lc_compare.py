"""Stage 4 light curves of a variant against a base (production, or our rerun ctrl): per channel, the rms of the
fractional flux difference, the mask agreement, the median error ratio, and the change of the raw transit depth
(1 - in-transit median / out-of-transit median, after the 250-integration trim; no fit) in ppm.

usage: python lc_compare.py BASE_LCDATA VARIANT_LCDATA [LABEL]
"""

import sys

import numpy as np
import xarray as xr

CLIP = 250
# Ingress and egress (BMJD_TDB) from the production orbit: t0 59963.96876, T14 2.739 h
T0, HALF = 59963.96876355709, 0.5 * 2.73864 / 24


def raw_depth(t, f, m):
    keep = np.logical_not(m) & np.isfinite(f)
    keep[:CLIP] = False
    intr = keep & (np.abs(t - T0) < 0.6 * HALF)
    out = keep & (np.abs(t - T0) > 1.1 * HALF)
    return 1 - np.median(f[intr]) / np.median(f[out])


a, b = xr.open_dataset(sys.argv[1]), xr.open_dataset(sys.argv[2])
label = sys.argv[3] if len(sys.argv) > 3 else "variant"
t = a.time.values
assert np.allclose(t, b.time.values, atol=1e-9)
wave = 0.5 * (a.wave_low.values + a.wave_hi.values)
print(f"{label}: ch wave  rms(dflux/flux) ppm  masks differ  err ratio  d(raw depth) ppm  white-flux ratio")
dd = []
for ch in range(a.data.shape[0]):
    fa, fb = a.data.values[ch], b.data.values[ch]
    ma, mb = a.mask.values[ch].astype(bool), b.mask.values[ch].astype(bool)
    ok = np.logical_not(ma | mb)
    rel = fb[ok] / np.median(fb[ok]) - fa[ok] / np.median(fa[ok])
    er = np.median(b.err.values[ch][ok] / fb[ok]) / np.median(a.err.values[ch][ok] / fa[ok])
    d = (raw_depth(t, fb, mb) - raw_depth(t, fa, ma)) * 1e6
    dd.append(d)
    print(
        f"  {ch:02d} {wave[ch]:6.3f} {np.std(rel) * 1e6:9.1f} {int(np.sum(ma != mb)):6d} {er:9.4f} {d:9.1f} "
        f"{np.median(fb[ok]) / np.median(fa[ok]):9.5f}"
    )
dd = np.array(dd)
print(
    f"{label}: raw depth change mean {dd.mean():+.1f} rms {dd.std():.1f} ppm; 5-7 um {dd[wave < 7].mean():+.1f}, "
    f"7-10 um {dd[wave >= 7].mean():+.1f}"
)
