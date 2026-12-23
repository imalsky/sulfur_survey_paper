"""Check 1 of the injection trace: fit the ratio of the injected to the real Stage 4 light curves (control arm) per bin
with the injected shape, so the fit model cannot mismatch. Prints recovered - truth per bin, slope, mean, band.
usage: trace1.py TARGET SET (SET: inj or stress)"""
import glob
import json
import sys

import batman
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import R, VISITS  # noqa: E402
import s12inj  # noqa: E402
import fitlabel  # noqa: E402
import compare  # noqa: E402

T, SET = sys.argv[1], sys.argv[2]
load, fit, fl = fitlabel.adapter(T)
real = load(glob.glob(f"{R}/{T}/s4/real_ctrl/**/*LCData.h5", recursive=True)[0])
inj = load(glob.glob(f"{R}/{T}/s4/{SET}_ctrl/**/*LCData.h5", recursive=True)[0])
assert np.allclose(real["t"], inj["t"])
C = np.load(f"{R}/{T}/fit/real_ctrl.npz")
truth = np.array(json.load(open(f"{R}/{T}/report.json"))["rowb"]["injection"][SET.rstrip("2")]["truth"])
pi = s12inj.transit_params(T)
t = real["t"]
ti = t + (pi.t0 - fl.ORBIT["t0"])
ui = (1 - batman.TransitModel(pi, ti).light_curve(pi)) / pi.rp**2
out, err = [], []
for i in range(len(truth)):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = fl.ORBIT["t0"], fl.PER, np.sqrt(C["depth"][i] * 1e-6), \
        fl.ORBIT["a"], fl.ORBIT["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(real["ld_quad"][i])
    lcr = batman.TransitModel(p, t).light_curve(p)
    r = inj["flux"][i] / real["flux"][i] - 1
    ok = np.isfinite(r)
    A = np.vstack([np.ones(ok.sum()), t[ok] - t.mean(), -ui[ok] / lcr[ok]]).T
    co, res, *_ = np.linalg.lstsq(A, r[ok], rcond=None)
    s2 = res[0] / (ok.sum() - 3)
    out.append(co[2] * 1e6 - truth[i])
    err.append(np.sqrt(np.linalg.inv(A.T @ A)[2, 2] * s2) * 1e6)
out, err = np.array(out), np.array(err)
w = 0.5 * (C["wave_low"] + C["wave_hi"])
sl, mn, _ = compare.line(w, out, err)
print("recovered - truth per bin:", np.round(out, 1))
print("per-bin error:", np.round(err, 1))
print("slope %.2f ppm/um  mean %.2f ppm  band %.2f ppm" % (sl, mn, compare.band_amp(w, out, err, VISITS[T]["band"])))
