"""Task 3 prediction test: per detector row, the row-step value m_r(t) = biweight location of columns 1800-2043
(pre-flat rateints, the cache), its time-median level, and its transit-shaped part kappa_r with a moving-block
bootstrap error (L 20). If starlight past column 1800 makes kappa, kappa_r follows the trace rows (about 25-45) and
the level there exceeds the far rows; if it is detector/background, kappa_r is flat in rows.
usage: s3_kappa_rows.py TAG"""
import glob
import sys

import batman
import numpy as np
from astropy.stats import biweight_location

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F  # noqa: E402

ITEM = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
tag = sys.argv[1]
ms, ts = [], []
for f in sorted(glob.glob(f"{ITEM}/cache/{tag}/seg*.npz")):
    z = np.load(f)
    s = z["sci"].astype(np.float64)
    s[:, :90][z["bad"]] = np.nan
    ms.append(biweight_location(s[:, :, 1800:2044], axis=2, ignore_nan=True))
    ts.append(z["time"])
m = np.concatenate(ms)
t = np.concatenate(ts) + 2400000.5
assert len(t) == F.NINT
np.save(f"{ITEM}/logs/rowstep_{tag}.npy", m)
k = F.keep_mask(F.OUR_CLIP)
o = F.OURS_ORBIT
p = batman.TransitParams()
p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", [0.15, 0.2]
tr = batman.TransitModel(p, t).light_curve(p) - 1
tr = tr / tr.min()
tl = t - t[k].mean()
X = np.column_stack([np.ones(k.sum()), tl[k], tr[k]])
pinv = np.linalg.pinv(X)
rng = np.random.default_rng(5)
n, L = k.sum(), 20
nblk = int(np.ceil(n / L))
idxs = [(rng.integers(0, n - L + 1, nblk)[:, None] + np.arange(L)[None]).ravel()[:n] for _ in range(500)]
bands = {"0-3 ref": (0, 4), "4": (4, 5), "5-24": (5, 25), "25-45 trace": (25, 46), "46-75": (46, 76), "76-129": (76, 130),
         "130-140 star": (130, 141), "141-200": (141, 201), "201-251": (201, 252), "252-255": (252, 256)}
print(f"{tag}: row-step value m_r = biweight(cols 1800-2043); kappa (DN/s per pixel) +- block bootstrap; level = median m")
for name, (a, b) in bands.items():
    c = np.nanmean(m[:, a:b], axis=1)[k]
    if not np.all(np.isfinite(c)):
        print(f"rows {name:14s}: not finite"); continue
    co = pinv @ c
    res = c - X @ co
    bs = [(pinv @ (X @ co + res[i]))[2] for i in idxs]
    print(f"rows {name:14s}: level {np.median(c):+8.4f}  kappa {co[2]:+.5f} +- {np.std(bs):.5f}")
c = np.nanmean(m[:, 25:46], axis=1)[k] - np.nanmean(m[:, 141:252], axis=1)[k]
co = pinv @ c; res = c - X @ co
bs = [(pinv @ (X @ co + res[i]))[2] for i in idxs]
print(f"trace rows minus far rows 141-251: kappa {co[2]:+.5f} +- {np.std(bs):.5f}; x19 rows (aperture) {19 * co[2]:+.4f} +- {19 * np.std(bs):.4f} DN/s")
