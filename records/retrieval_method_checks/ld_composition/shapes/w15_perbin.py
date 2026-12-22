"""Per-bin WASP-15b depths: ours (our orbit+LD), our orbit + Kirk et al. LD, and Kirk orbit+LD, on our light curves.

Same refits as depth_offsets/run_wasp15b.py rungs 1, 3 and 4 (their recovered coefficients from its saved csv).
usage: w15_perbin.py DET   (run with the .eureka-env python)
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402
import run_wasp15b as W  # noqa: E402

det = sys.argv[1]
v = L.our_visit("WASP-15b", det)
kld = np.loadtxt(f"{W.OUT}/{det}_their_ld.csv", delimiter=",")
kw = dict(steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
a = (v["time"], v["flux"], v["err"], v["mask"])
d1 = L.fit_all(*a, v["orbit"], v["ld"], **kw)[0]
d3 = L.fit_all(*a, v["orbit"], kld, **kw)[0]
d4 = L.fit_all(*a, W.KOS[det], kld, **kw)[0]
np.savetxt(f"w15_{det}.csv", np.c_[v["wave"], v["d_emcee"], d1, d3, d4, v["e_ours"]], delimiter=",",
           header="wave,d_emcee,d_ours,d_their_ld,d_their_ld_orbit,e_ours")
for n, d in (("LD", d3), ("LD+orbit", d4)):
    dd = (d - d1) * 1e6
    c = np.polyfit(v["wave"], dd, 1)
    print(f"{det} {n}: median {np.median(dd):+.1f} ppm, slope {c[0]:+.1f} ppm/um, rms about line {np.std(dd - np.polyval(c, v['wave'])):.1f}")
