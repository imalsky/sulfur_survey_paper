"""HAT-P-30b NRS2 per-bin depth change from Claringbold et al.'s limb darkening (our orbit, our light curves).

Rung 3 of depth_offsets' HAT-P-30b split, with their recovered coefficients from its saved csv.
"""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402

v = L.our_visit("HAT-P-30b", "nrs2")
kld = np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/hatp30b/HAT-P-30b_nrs2_their_ld.csv", delimiter=",")
kw = dict(steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
a = (v["time"], v["flux"], v["err"], v["mask"])
d1 = L.fit_all(*a, v["orbit"], v["ld"], **kw)[0]
d3 = L.fit_all(*a, v["orbit"], kld, **kw)[0]
np.savetxt("h30_nrs2.csv", np.c_[v["wave"], d1, d3], delimiter=",", header="wave,d_ours,d_their_ld")
dd = (d3 - d1) * 1e6
c = np.polyfit(v["wave"], dd, 1)
print(f"HAT-P-30b nrs2 LD: median {np.median(dd):+.1f} ppm, slope {c[0]:+.1f} ppm/um, rms about line {np.std(dd - np.polyval(c, v['wave'])):.1f}")
