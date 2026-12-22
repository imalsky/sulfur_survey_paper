"""HAT-P-1b NRS2: depth-error level of fixed versus free-u fits of our production light curves, against the
published Eureka! errors (a fit with free or loosely-priored LD has larger depth errors)."""
import sys

import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl  # noqa: E402

LC = fl.load("nrs2")
_, dE, eE = fl.reference("NRS2", "EurTD")
_, dT, eT = fl.reference("NRS2", "TswTD")
for free in (False, True):
    v = [fl.Fitter(LC, ch, LC["ld_quad"][ch]).fit(free_u=free) for ch in range(len(eE))]
    ee = np.array([2 * x["rp"] * x["rp_err"] * 1e6 for x in v])
    print(f"free_u={free}: median error {np.median(ee):.1f} ppm; ratio to Eureka! {np.median(ee / eE):.3f}, to Tswift {np.median(ee / eT):.3f}")
