"""Recover Tiberius white-light u1, u2 from the white best-fit model (Table 1 per-detector orbit free)."""
import batman, h5py, numpy as np
from scipy.optimize import least_squares
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets/ngts2b/rec/NGTS2b/"
for D in ("nrs1", "nrs2"):
    h = h5py.File(R + f"NGTS-2b-Tiberius-white-light-curve_{D}.h5")
    t = np.array(h["time"], dtype=float) - 2400000.5
    M = np.array(h["WL_best_fit_model"], dtype=float); g = M > 0
    q = batman.TransitParams(); q.per, q.ecc, q.w, q.limb_dark, q.u, q.rp, q.a, q.inc, q.t0 = 4.5111230, 0, 90, "quadratic", [0.1, 0.2], 0.1, 7.7, 87.3, 60501.38923
    m = batman.TransitModel(q, t[g])
    def r(p):
        q.rp, q.u, q.a, q.inc, q.t0 = p[0], [p[1], p[2]], p[3], p[4], p[5]
        return m.light_curve(q) * (p[6] + p[7] * (t[g] - t.mean())) - M[g]
    s = least_squares(r, [0.0993, 0.1, 0.2, 7.7, 87.3, 60501.38923, 1, 0], x_scale=[1e-3, 1e-2, 1e-2, 1e-2, 1e-2, 1e-5, 1e-4, 1e-4], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    print(D, repr(s.x.tolist()), "resid", np.abs(s.fun).max())
