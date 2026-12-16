"""WASP-96b: the depth offset that the two orbits alone give.

A noise-free light curve made with the published orbit (a/R* 8.989, i 85.343 deg) is fitted with
this reduction's orbit (a/R* 9.056, i 85.412 deg), Rp/R* and a linear baseline free, limb darkening
the same on both sides. Prints the fitted minus true depth, in ppm, per detector.
"""

import batman
import numpy as np
from scipy.optimize import least_squares

PERIOD_D = 3.425256402
PUBLISHED = (8.989022994, 85.34301656)
OURS = (9.056069526023977, 85.41170396979439)
TRUE_DEPTH = 0.0142
LIMB_DARKENING = {"nrs1": [0.10453847251303033, 0.11878738202379231], "nrs2": [0.0905351909656959, 0.09125741333961554]}
time_d = np.linspace(-2.45, 2.45, 152) / 24  # 152 integrations over the 4.9 h visit


def model(rp, orbit, u):
    """Return the quadratic limb-darkened transit light curve on the visit's time grid for a radius ratio and orbit."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = (
        0.0,
        PERIOD_D,
        rp,
        orbit[0],
        orbit[1],
        0.0,
        90.0,
        "quadratic",
        u,
    )
    return batman.TransitModel(p, time_d).light_curve(p)


for det, u in LIMB_DARKENING.items():
    truth = model(np.sqrt(TRUE_DEPTH), PUBLISHED, u)
    fit = least_squares(
        lambda x: (x[1] + x[2] * time_d) * model(x[0], OURS, u) - truth,
        [0.119, 1.0, 0.0],
        x_scale=[1e-3, 1e-4, 1e-3],
        xtol=1e-14,
        ftol=1e-14,
    )
    print(
        f"{det}: depth with our orbit minus depth with the published orbit "
        f"{1e6 * (fit.x[0] ** 2 - TRUE_DEPTH):+.0f} ppm "
        f"(fit residual rms {1e6 * np.std(fit.fun):.0f} ppm)"
    )
