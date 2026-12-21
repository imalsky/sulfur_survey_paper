"""Rung: least-squares fit at production settings against the science R100 spectrum (emcee)."""
import sys, time
import numpy as np
from lib import load, fit_one
p = sys.argv[1]
L = load(p)
cut = [c for c in L["clip"] if c[0] == 0][0][1]
t0 = time.time()
r = [fit_one(L, ch, cut, L["ramp"]) for ch in range(len(L["wave"]))]
dep = np.array([x["depth"] for x in r]); err = np.array([x["err"] for x in r])
d = (dep - L["depth_sci"]) * 1e6
print(p, "cut", cut, "ramp", L["ramp"], "dt", round(L["dt_s"], 3), f"{time.time()-t0:.0f}s")
print(" lsq-emcee ppm: mean %.1f rms %.1f max %.1f ; in err: rms %.2f ; err ratio median %.3f" % (
    d.mean(), d.std(), np.abs(d).max(), np.sqrt(np.mean((d/(L['err_sci']*1e6))**2)), np.median(err / L["err_sci"])))
print(" sci err ppm median %.0f" % np.median(L["err_sci"]*1e6))
if L["ramp"]:
    print(" r1 best", [round(x["r1"],1) for x in r]); print(" edge weights lo/hi", [(round(x["w_edge_lo"],2), round(x["w_edge_hi"],2)) for x in r])
    print(" r1 emcee", np.round(L["em"]["r1"].to_numpy(),1))
