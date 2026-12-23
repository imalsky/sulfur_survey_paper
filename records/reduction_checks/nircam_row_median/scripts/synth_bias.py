"""Noiseless check of the injection's recovery bias: per channel, the production fitted transit plus the injected
deficit (injection orbit and u = [0.1, 0.1]), fitted with the production model (fitlib, held limb darkening and
orbit). Prints recovered minus injected depth per bin and its slope / mean.
usage: synth_bias.py TARGET (HD189733b_F444W only)"""
import glob
import sys

import batman
import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import R  # noqa: E402
import s12inj  # noqa: E402
import fitlabel  # noqa: E402

T = sys.argv[1]
load, fit, fl = fitlabel.adapter(T)
f = glob.glob(f"{R}/{T}/s4/real_ctrl/**/*LCData.h5", recursive=True)[0]
lc = load(f)
C = np.load(f"{R}/{T}/fit/real_ctrl.npz")
rep = __import__("json").load(open(f"{R}/{T}/report.json"))
truth = np.array(rep["rowb"]["injection"]["inj"]["truth"])
pi = s12inj.transit_params(T)
toff = float(np.load(f"{R}/{T}/fit/real_ctrl.npz")["t"][0]) if False else None
t = lc["t"]
# fitlib times are BMJD minus its offset; the injection works in BMJD
off = pi.t0 - fl.ORBIT["t0"]
ti = t + off
ui = (1 - batman.TransitModel(pi, ti).light_curve(pi)) / pi.rp**2
out = []
for i in range(len(truth)):
    u = lc["ld_quad"][i]
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = fl.ORBIT["t0"], fl.PER, np.sqrt(C["depth"][i] * 1e-6), \
        fl.ORBIT["a"], fl.ORBIT["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    base = batman.TransitModel(p, t).light_curve(p)
    e = np.full(len(t), 1e-4)
    r0 = fl.Fitter(t, base, e, u).fit()["rp"] ** 2 * 1e6
    r1 = fl.Fitter(t, base - truth[i] * 1e-6 * ui, e, u).fit()["rp"] ** 2 * 1e6
    out.append(r1 - r0 - truth[i])
out = np.array(out)
w = 0.5 * (C["wave_low"] + C["wave_hi"])
print("t0 offset (d):", off)
print("recovered - injected per bin:", np.round(out, 1))
print("slope %.2f ppm/um, mean %.2f ppm" % (np.polyfit(w - w.mean(), out, 1)[0], out.mean()))
