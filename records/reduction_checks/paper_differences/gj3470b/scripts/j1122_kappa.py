"""Transit-shaped part of the reference-row (rows 0-3) mean in jwst 1.12.2 rateints, per amplifier (parities
averaged), plain and 3-sigma-clipped (j1122_refts.py output). Subtracting this mean per amplifier (the refpix-b
reading) shifts an aperture of N rows by -c(t) N per column, so its depth change is kappa N / F (ppm with F in DN/s
per column); quoted for N = 11 (aperture hw 5) and N = 19 (hw 9) at F = 2556 / 4577 / 3992 DN/s (the three
wavelength regions of the kappa formula in findings.md). Error: moving-block bootstrap, L 20, 1000 draws.
usage: j1122_kappa.py"""
import glob
import sys

import batman
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope")
import fitlib as F  # noqa: E402

I = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
zs = [np.load(f) for f in sorted(glob.glob(f"{I}/logs/j1122_ref_seg*.npz"))]
t = np.concatenate([z["t"] for z in zs])
assert len(t) == F.NINT, len(t)
k = F.keep_mask(F.OUR_CLIP)
o = F.OURS_ORBIT
p = batman.TransitParams()
p.t0, p.per, p.a, p.inc, p.ecc, p.w, p.rp, p.limb_dark, p.u = o["t0"], o["per"], o["a"], o["inc"], 0, 90, 0.077, "quadratic", [0.15, 0.2]
tb = t - 2400000.5 if o["t0"] < 2400000 else t
tr = batman.TransitModel(p, tb).light_curve(p) - 1
assert tr.min() < -1e-3, "no transit in the time grid: check the time system"
tr = tr / tr.min()
n, L = k.sum(), 20
X = np.column_stack([np.ones(n), (tb - tb[k].mean())[k], tr[k]])
pinv = np.linalg.pinv(X)
rng = np.random.default_rng(3)
idxs = [(rng.integers(0, n - L + 1, int(np.ceil(n / L)))[:, None] + np.arange(L)[None]).ravel()[:n] for _ in range(1000)]


def kap(v):
    v = v[k]
    co = pinv @ v
    r = v - X @ co
    return co[2], np.std([(pinv @ (X @ co + r[i]))[2] for i in idxs])


for name in ("plain", "clip"):
    a = np.concatenate([z[name] for z in zs]).mean(2)
    for j in range(4):
        kk, e = kap(a[:, j])
        print(f"{name} amp {j + 1}: kappa {kk:+.4f} +- {e:.4f} DN/s/pix | depth N=11 {kk * 11 / 2556 * 1e6:+.0f} to {kk * 11 / 4577 * 1e6:+.0f} ppm "
              f"(err {e * 11 / 3992 * 1e6:.0f}); N=19 {kk * 19 / 3992 * 1e6:+.0f} ppm (err {e * 19 / 3992 * 1e6:.0f})")
    kk, e = kap(a[:, 0] - a[:, 1:].mean(1))
    print(f"{name} amp1 - mean(amps 2-4): kappa {kk:+.4f} +- {e:.4f} ({kk / e:+.2f} sigma)")
    kk, e = kap(a.mean(1))
    print(f"{name} all amps: kappa {kk:+.4f} +- {e:.4f}; rms per integration {np.std(a[k], 0).round(3)}")
