"""Check 1 / closure of the injection trace on a partial injected set: per bin, the ratio of the injected to the real
Stage 4 light curve (control arm), matched by time, fitted for the depth with the injected shape divided by the
control's own fitted transit, times a straight line in time. Integrations of the fit's CLIP are left out.
usage: trace1b.py TARGET SET [MATCHSET] (SET: inj, inj2, ...; the truth is that of the realistic injection)"""
import glob
import json
import sys

import batman
import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import R, VISITS  # noqa: E402
import s12inj  # noqa: E402
import fitlabel  # noqa: E402
import compare  # noqa: E402

T, SET = sys.argv[1], sys.argv[2]
_, _, fl = fitlabel.adapter(T)


def raw(label):
    f = glob.glob(f"{R}/{T}/s4/{label}/**/*LCData.h5", recursive=True)[0]
    with h5py.File(f, "r") as h:
        fx, m = h["data"][:].astype(float), h["mask"][:].astype(bool)
        fx[m] = np.nan
        return h["time"][:].astype(float), fx, h["exotic-ld_quad"][:]


tr, fr, ld = raw("real_ctrl")
ti_, fi, _ = raw(f"{SET}_ctrl")
idx = np.searchsorted(tr, ti_)
assert np.allclose(tr[idx], ti_, atol=1e-9, rtol=0)
keep = idx >= fl.CLIP
if len(sys.argv) > 3:  # restrict to the integrations of another set (same span for a fair comparison)
    tm, _, _ = raw(f"{sys.argv[3]}_ctrl")
    keep &= np.isin(np.round(ti_, 9), np.round(tm, 9))
idx, fi = idx[keep], fi[:, keep]
C = np.load(f"{R}/{T}/fit/real_ctrl.npz")
truth = np.array(json.load(open(f"{R}/{T}/report.json"))["rowb"]["injection"]["inj"]["truth"])
pi = s12inj.transit_params(T)
t = tr[idx]  # BMJD
ui = (1 - batman.TransitModel(pi, t).light_curve(pi)) / pi.rp**2
off = pi.t0 - fl.ORBIT["t0"]
out, err = [], []
for i in range(len(truth)):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = fl.ORBIT["t0"], fl.PER, np.sqrt(C["depth"][i] * 1e-6), \
        fl.ORBIT["a"], fl.ORBIT["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(ld[i])
    lcr = batman.TransitModel(p, t - off).light_curve(p)
    r = fi[i] / fr[i, idx] - 1
    ok = np.isfinite(r)
    A = np.vstack([np.ones(ok.sum()), t[ok] - t.mean(), -ui[ok] / lcr[ok]]).T
    co, res, *_ = np.linalg.lstsq(A, r[ok], rcond=None)
    s2 = res[0] / (ok.sum() - 3)
    out.append(co[2] * 1e6 - truth[i])
    err.append(np.sqrt(np.linalg.inv(A.T @ A)[2, 2] * s2) * 1e6)
out, err = np.array(out), np.array(err)
w = 0.5 * (C["wave_low"] + C["wave_hi"])
sl, mn, _ = compare.line(w, out, err)
print(f"{SET}: {len(t)} integrations, u max {ui.max():.3f}")
print("recovered - truth per bin:", np.round(out, 1))
print("per-bin error:", np.round(err, 1))
print("slope %.2f ppm/um  mean %.2f ppm  band %.2f ppm" % (sl, mn, compare.band_amp(w, out, err, VISITS[T]["band"])))
