"""Linear estimate of the refitted MIRI bin's shift, for stand-in posteriors weighted by L^b (nas/temper.py).

For a Gaussian posterior the shift in its own sigma is sqrt(b) * cov_b(theta, D) / sd_b(theta), with D the change of ln L.
"""
import json
import sys

import numpy as np
from miri_bin import HERE, HI, LO, PAR, REFIT, log_l

for arg in sys.argv[1:]:
    name, b = arg.split(":")
    b, run = float(b), HERE / "runs" / name
    s, r, o = np.load(run / "spectra.npz"), np.load(run / "rows.npz"), np.load(run / "observations.npz")
    ref, iw = json.loads((run / "config.nas.json").read_text())["offset_reference"], r["iw"] / r["iw"].sum()
    d, sig, g = o["depth"], o["sigma"], o["group"].astype(str)
    bins, every = (o["wl_lo"] >= LO - 0.01) & (o["wl_hi"] <= HI + 0.01), np.ones(len(d), bool)
    old, new, err = REFIT[name.split("_")[0]]
    base = log_l(s["mu"], d, sig, g, ref, every)
    D = {"refitted": log_l(s["mu"], np.where(bins, 1e-6 * new, d), np.where(bins, 1e-6 * err, sig), g, ref, every) - base, "dropped": log_l(s["mu"], d, sig, g, ref, np.logical_not(bins)) - base}
    names = [str(k) for k in s["names"]]
    for lab, x in D.items():
        x = x - iw @ x
        out = []
        for q, k in PAR.items():
            t = s["theta"][:, names.index(k)]
            t = t - iw @ t
            out.append(f"{q} {np.sqrt(b) * (iw @ (t * x)) / np.sqrt(iw @ t**2):+.2f}")
        print(f"{name:36s} b {b:.3f} {lab:9s} sd of D {np.sqrt(iw @ x**2):.2f}  " + "  ".join(out))
