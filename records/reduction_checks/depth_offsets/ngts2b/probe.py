"""Recover Fairman et al.'s Tiberius orbit and quadratic LD from their noiseless best-fit models (transit x line)."""
import batman, h5py, numpy as np
from scipy.optimize import least_squares
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/ngts2b/rec/NGTS2b/"
P = 4.5111230
for D in ("nrs1", "nrs2"):
    h = h5py.File(R + f"NGTS-2b-Tiberius-spectroscopic-light-curves_{D}_R100.h5")
    t = np.array(h["time"], dtype=float); M = np.array(h["wb_best_fit_model"], dtype=float)
    print(D, "time", t[:2], "zeros", (M[0] == 0).sum())
    for k in (0, 15, 29):
        g = M[k] > 0
        def r(p, free_orbit=True):
            q = batman.TransitParams()
            q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark = p[5], P, p[3], p[4], 0, 90, "quadratic"
            q.rp, q.u = p[0], [p[1], p[2]]
            return (batman.TransitModel(q, t[g]).light_curve(q) * (p[6] + p[7] * (t[g] - t.mean())) - M[k][g])
        best = None
        for a0 in (7.6, 7.7, 7.8):
            s = least_squares(r, [0.099, 0.1, 0.2, a0, 87.3, 60501.38923 if t.mean() < 1e6 else 2460501.88923, 1.0, 0.0],
                              x_scale=[1e-3, 1e-2, 1e-2, 1e-2, 1e-2, 1e-5, 1e-4, 1e-4], xtol=1e-15, ftol=1e-15, gtol=1e-15)
            if best is None or s.cost < best.cost: best = s
        print(D, k, repr(best.x.tolist()), "resid", np.abs(best.fun).max())
