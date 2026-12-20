"""Depth and 1-sigma error of each slope estimator on the aperture-summed ramps (ramp_sums.npz, after linearity).

usage: ramp_depth_err.py RAMP_SUMS_NPZ
Same model as measure.py (paper orbit, white Stagger quadratic LD, linear baseline); the error is from the least
squares Jacobian scaled by the residual rms. Differences between estimators share the photons, so the paired
difference last-minus-first against the uniform slope is fitted too.
"""

import sys

import batman
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M  # noqa: E402

d = np.load(sys.argv[1])
t = d["time"].astype("<f8")
u = M.stagger_quad([2.87], [3.72])[0]


def fit(y):
    y = y / np.median(y)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = (
        M.PUB_ORBIT["t0"],
        M.PERIOD,
        0.119,
        M.PUB_ORBIT["a"],
        M.PUB_ORBIT["inc"],
        0.0,
        90.0,
    )
    p.limb_dark, p.u = "quadratic", list(u)
    m = batman.TransitModel(p, t)
    tm = t - t.mean()

    def r(x):
        p.rp = x[0]
        return (x[1] + x[2] * tm) * m.light_curve(p) - y

    s = least_squares(r, [0.119, 1.0, 0.0], x_scale=[1e-3, 1e-4, 1e-3], xtol=1e-12, ftol=1e-12)
    cov = np.linalg.inv(s.jac.T @ s.jac) * np.sum(s.fun**2) / (t.size - 3)
    return s.x[0] ** 2 * 1e6, 2 * s.x[0] * np.sqrt(cov[0, 0]) * 1e6


def ols(S, g0, g1):
    g = np.arange(g0, g1)
    x = g - g.mean()
    return (S[:, g0:g1] * x).sum(axis=1) / (x * x).sum()


S = d["S_lin"]
n = S.shape[1]
for name, y in (
    ("uniform slope 0-127", ols(S, 0, n)),
    ("last - first", S[:, -1] - S[:, 0]),
    ("slope 0-31", ols(S, 0, 32)),
    ("slope 32-63", ols(S, 32, 64)),
    ("slope 64-95", ols(S, 64, 96)),
    ("slope 96-127", ols(S, 96, 128)),
):
    dep, err = fit(y)
    print(f"{name:20s} {dep:9.1f} +- {err:6.1f}")
