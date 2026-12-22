"""White-light chi-square of a held orbit (rp, c0, c1 [+ steps] free): the data's verdict on an orbit alternative."""
import batman
import numpy as np
from scipy.optimize import least_squares

import orb


def white_chi2(v, orbit):
    """Returns (chi2, dof) of the white-light fit with the orbit held."""
    t, f, e, g = orb._white_data(v)
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = 0.1, "quadratic", list(v["ldw"][0]) if v["ldw"].ndim > 1 else list(v["ldw"])
    m = batman.TransitModel(q, t)
    ns = len(v["steps_t"])

    def resid(x):
        q.rp = x[0]
        lc = m.light_curve(q) * (x[1] + x[2] * (t - t.mean()))
        for j, ts in enumerate(v["steps_t"]):
            lc = lc * (1.0 + x[3 + j] * (t >= ts))
        return (lc - f) / e

    sol = least_squares(resid, [0.12, 1.0, 0.0] + [0.0] * ns, bounds=([0, 0.5, -1] + [-0.1] * ns, [0.5, 1.5, 1] + [0.1] * ns),
                        x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
    return float(np.sum(sol.fun**2)), int(t.size - (3 + ns))
