"""Noiseless recovery through the production fit of a generic visit: per bin, the control's fitted transit (its
LD, the epf orbit) minus truth x the injector's unit-depth deficit (same LD and orbit, rp of orbit.json), fitted
with the production model; prints recovered - truth. usage: synth_bias2.py TARGET"""
import glob
import json
import sys

import batman
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/rowtest/scripts")
from rowcfg import R  # noqa: E402
import s12inj4  # noqa: E402
import fitlabel  # noqa: E402

T = sys.argv[1]
load, fit, ns = fitlabel.adapter(T)
lc = load(glob.glob(f"{R}/{T}/s4/real_ctrl/S4_*/*/*LCData.h5")[0])
C = np.load(f"{R}/{T}/fit/real_ctrl.npz")
truth = np.array(json.load(open(f"{R}/{T}/report.json"))["rowb"]["injection"]["inj"]["truth"])
pi = s12inj4.transit_params(T)
t = lc["t"]
tb = t + ns.TIME_OFFSET
out = []
for i in range(len(truth)):
    u = list(lc["ld_quad"][i])
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = ns.ORBIT["t0"], ns.PER, np.sqrt(C["depth"][i] * 1e-6), \
        ns.ORBIT["a"], ns.ORBIT["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", u
    base = batman.TransitModel(p, t).light_curve(p)
    q = batman.TransitParams()
    q.t0, q.per, q.rp, q.a, q.inc, q.ecc, q.w = pi.t0, pi.per, pi.rp, pi.a, pi.inc, 0.0, 90.0
    q.limb_dark, q.u = "quadratic", u
    ui = (1 - batman.TransitModel(q, tb).light_curve(q)) / q.rp**2
    e = np.full(len(t), 1e-4)
    r0 = fit(t, base, e, u)[0]["rp"] ** 2 * 1e6
    r1 = fit(t, base - truth[i] * 1e-6 * ui, e, u)[0]["rp"] ** 2 * 1e6
    out.append(r1 - r0 - truth[i])
print("recovered - truth, noiseless:", np.round(out, 2))
print("mean %.2f" % np.mean(out))
