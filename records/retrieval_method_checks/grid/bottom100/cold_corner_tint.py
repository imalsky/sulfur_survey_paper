"""T(100 bar) at the cold corner of each survey spec's T-P prior, at Tint 300 K and 200 K.

The corner of scratch/deep_bottom/round3/run_case3.py: log10 kappa -4 (stepped up by 0.1 dex until the ART grid,
10 to 1e-8 bar, stays inside [220, 2980] K), gamma 2, Tirr at the prior floor. Guillot from kappa_floor.py.
"""

import sys

import numpy as np
import yaml


def guillot(p, g, kap, gam, Tint, Tirr):
    """kappa_floor.py's Guillot profile, f = 1/4 (copied: importing that script runs it)."""
    tau = p * 1e6 * kap / g
    s3 = np.sqrt(3.0)
    fac = 2 / 3 + 1 / (gam * s3) + (gam / s3 - 1 / (gam * s3)) * np.exp(-gam * tau * s3)
    return (0.75 * Tint**4 * (2 / 3 + tau) + 0.75 * 0.25 * Tirr**4 * fac) ** 0.25


P_ART = np.logspace(1, -8, 200)
for path in sys.argv[1:]:
    c = yaml.safe_load(open(path))["config"]
    g, tirr = c["tp_gravity_cgs"], c["prior_Tirr"][0]
    row = []
    for tint in (300.0, 200.0):
        lk = -4.0
        while True:
            T = guillot(P_ART, g, 10**lk, 2.0, tint, tirr)
            if T.min() >= 220.0 and T.max() <= 2980.0:
                break
            lk = round(lk + 0.1, 6)
        row.append(
            f"Tint {tint:.0f}: log10 kappa {lk:+.1f}, T(100 bar) {guillot(100.0, g, 10**lk, 2.0, tint, tirr):.0f} K"
        )
    print(f"{path.split('/')[-1][:-9]:10s} " + "; ".join(row))
