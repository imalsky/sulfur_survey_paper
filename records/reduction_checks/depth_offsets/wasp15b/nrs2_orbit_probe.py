"""Recover the orbit and limb darkening behind Kirk et al.'s NRS2 transit models (orbit free per channel)."""
import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

h = h5py.File("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/baseline_w15/published/light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5")
for D in ("NRS1", "NRS2"):
    t = np.array(h[f"{D}_time"])
    i = np.arange(t.size)
    g = np.isfinite(t)
    t = np.interp(i, i[g], t[g])
    tm = np.array(h[f"{D}_transit_models"])
    print(D, "nan times", int((np.logical_not(g)).sum()))
    for k in (0, 15, 29):
        q = batman.TransitParams()
        q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark, q.u, q.rp = 60336.166398, 3.7520997, 7.5263, 86.1373, 0, 90, "quadratic", [0.1, 0.1], 0.09
        m = batman.TransitModel(q, t)

        def r(p):
            q.rp, q.u, q.a, q.inc, q.t0 = p[0], [p[1], p[2]], p[3], p[4], p[5]
            return m.light_curve(q) - tm[k]

        s = least_squares(r, [0.094, 0.1, 0.2, 7.5, 86.1, 60336.1664], x_scale=[1e-3, 1e-2, 1e-2, 1e-2, 1e-2, 1e-5],
                          xtol=1e-15, ftol=1e-15, gtol=1e-15)
        print(D, k, repr(s.x[3:].tolist()), "max resid", np.abs(s.fun).max())
