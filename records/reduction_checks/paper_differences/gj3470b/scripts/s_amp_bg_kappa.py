"""Where does the amplifier-1 step of the Pegasus-background arms come from? Per amplifier, per integration, the
median (one 3-sigma clip) of pre-flat rateints pixels in the far rows the Pegasus background uses (76-129, 141-251)
and in the local rows ctrl uses (5-19 and 49-63, per column outside the trace +-14), over the trace columns 15-1708.
Transit-shaped part kappa (DN/s per pixel) with a moving-block bootstrap error (L 20), and amp-1 minus mean of amps
2-4. Prediction if a physical, transit-correlated light pattern in amplifier 1 makes the step: kappa_far(amp 1) -
kappa_far(others) of order -(step x F / 19 rows) ~ 0.007 DN/s per pixel and significant.
usage: s_amp_bg_kappa.py TAG"""
import glob
import sys

import batman
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F  # noqa: E402

I = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
tag = sys.argv[1]
yr = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item2/spectra/state/trace.npy")
y = np.arange(256)[:, None]
far = (((y >= 76) & (y <= 129)) | ((y >= 141) & (y <= 251))) * np.ones((1, 2048), bool)
loc = ((y >= 5) & (y < 64) & (np.abs(y - yr[None, :]) > 14) & ~((y >= 20) & (y <= 48)))
amps = [(15, 512), (512, 1024), (1024, 1536), (1536, 1709)]
vals = {k: [] for k in ("far", "loc")}
ts = []


def cmed(v):
    v = v[np.isfinite(v)]
    m, s = np.median(v), np.std(v)
    return np.median(v[np.abs(v - m) < 3 * s])


for f in sorted(glob.glob(f"{I}/cache/{tag}/seg*.npz")):
    z = np.load(f)
    s = z["sci"]
    ts.append(z["time"])
    for name, msk in (("far", far), ("loc", loc)):
        row = []
        for a, b in amps:
            mm = msk[:, a:b]
            row.append([cmed(fr[:, a:b][mm]) for fr in s])
        vals[name].append(np.array(row).T)
t = np.concatenate(ts) + 2400000.5
k = F.keep_mask(F.OUR_CLIP)
o = F.OURS_ORBIT
p = batman.TransitParams()
p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", [0.15, 0.2]
tr = batman.TransitModel(p, t).light_curve(p) - 1
tr = tr / tr.min()
X = np.column_stack([np.ones(k.sum()), (t - t[k].mean())[k], tr[k]])
pinv = np.linalg.pinv(X)
rng = np.random.default_rng(2)
n, L = k.sum(), 20
idxs = [(rng.integers(0, n - L + 1, int(np.ceil(n / L)))[:, None] + np.arange(L)[None]).ravel()[:n] for _ in range(1000)]


def kap(c):
    co = pinv @ c
    r = c - X @ co
    return co[2], np.std([(pinv @ (X @ co + r[i]))[2] for i in idxs]), co[0]


for name in ("far", "loc"):
    v = np.concatenate(vals[name])[k]
    for j, (a, b) in enumerate(amps):
        kk, e, lev = kap(v[:, j])
        print(f"{tag} {name} amp cols {a}-{b}: level {lev:+.4f} kappa {kk:+.5f} +- {e:.5f} DN/s/pix")
    kk, e, _ = kap(v[:, 0] - v[:, 1:].mean(1))
    print(f"{tag} {name} amp1 - mean(amps 2-4): kappa {kk:+.5f} +- {e:.5f}")
    kk, e, _ = kap(v[:, 0] - v[:, 1])
    print(f"{tag} {name} amp1 - amp2: kappa {kk:+.5f} +- {e:.5f}")
