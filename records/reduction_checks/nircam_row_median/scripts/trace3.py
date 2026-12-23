"""Check 3 of the injection trace, at Stage 3: per column, the optimal spectrum of the injected set over the real one
(control arm), matched by time, fitted for the depth with the injected shape (and 1/lc of the real transit taken as
1 + fitted white depth, a <3% second-order term), times a line in time. Prints recovered / injected per group of
columns. usage: trace3.py TARGET SET"""
import glob
import sys

import batman
import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import R  # noqa: E402
import s12inj  # noqa: E402

T, SET = sys.argv[1], sys.argv[2]


def spec(label):
    f = glob.glob(f"{R}/{T}/s3/{label}/Stage3/S3_*/ap*_bg*/*SpecData.h5")[0]
    with h5py.File(f, "r") as h:
        return h["time"][:].astype(float), h["optspec"][:].astype(float), h["x"][:], h["wave_1d"][:], \
            h["stdspec"][:].astype(float)


tr, fr, x, w, sr = spec("real_ctrl")
ti, fi, xi, _, si = spec(f"{SET}_ctrl")
assert np.array_equal(x, xi)
idx = np.searchsorted(tr, ti)
assert np.allclose(tr[idx], ti, atol=1e-9, rtol=0)
M = np.load(f"{R}/{T}/inj_{SET}_model.npz")
dep = M["dep_ppm"][x]
pi = s12inj.transit_params(T)
ui = (1 - batman.TransitModel(pi, ti).light_curve(pi)) / pi.rp**2
pr = batman.TransitParams()
pr.t0, pr.per, pr.rp, pr.a, pr.inc, pr.ecc, pr.w, pr.limb_dark, pr.u = pi.t0, pi.per, 0.155, pi.a, pi.inc, 0, 90, \
    "quadratic", [0.1, 0.1]
lcr = batman.TransitModel(pr, ti).light_curve(pr)
A = np.vstack([np.ones(len(ti)), ti - ti.mean(), -ui / lcr]).T
for nm, Fi, Fr in (("optspec", fi, fr[idx]), ("stdspec", si, sr[idx])):
    r = Fi / Fr - 1
    ok = np.all(np.isfinite(r), axis=0)
    co = np.linalg.lstsq(A, np.where(np.isfinite(r), r, 0.0)[:, ok], rcond=None)[0][2] * 1e6
    rec = np.full(len(x), np.nan)
    rec[ok] = co
    print(nm, "recovered - injected (ppm), 12 groups of columns, blue to red:")
    order = np.argsort(w)
    g = np.array_split(order[np.isfinite(rec[order])], 12)
    print("  wave", np.round([np.mean(w[k]) for k in g], 2))
    print("  diff", np.round([np.median(rec[k] - dep[k]) for k in g], 1))
