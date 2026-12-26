"""How much shallower WASP-43b's own atmosphere can make MIRI than NIRSpec: equilibrium gases, clear and cloudy.

usage, from the survey folder: python <this file> > wasp43b_model.log   (petitRADTRANS python)
"""

import sys, numpy as np

sys.path.insert(0, "code/so2_significance")
import atmosphere as at

lo = np.array([2.87, 3.83, 5.0, 6.0, 7.5, 5.0])
hi = np.array([3.7, 5.15, 6.0, 7.5, 10.0, 10.0])
m = at.TransitModel(lo, hi, "MgSiO3_amorph_sol-gel")
RJ, RS, G = 7.1492e9, 6.957e10, 6.674e-8
print("ppm relative to NRS2: NRS1, MIRI 5-6, 6-7.5, 7.5-10, 5-10; NRS2 depth")
for z in (0, 1, 1.5):
    for T in (900, 1200, 1400):
        for cl in ((-30, 0.0), (-1.5, 0.0), (-2.5, 4.0)):
            for mie in (None, (-3.5, -1.0)):
                t = np.full(m.p_bar.size, float(T))
                g = G * 2.03 * 1.898e30 / (1.04 * RJ) ** 2
                d = m.depth(m.atmosphere(z, 0.55, t, 0.0), 1.04 * RJ, g, 0.667 * RS, cl, mie)
                if d is not None:
                    print(
                        f"log Z {z} T {T} cloud {cl} mineral {mie is not None}:",
                        " ".join(f"{(d[i] - d[1]) * 1e6:+5.0f}" for i in (0, 2, 3, 4, 5)),
                        f"{d[1] * 1e6:.0f}",
                    )
