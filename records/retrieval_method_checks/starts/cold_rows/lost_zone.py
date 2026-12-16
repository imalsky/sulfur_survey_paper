"""Where the cold-rows batch's lost rows sit in T(100 bar), at the run's Tint and at 100 K.

Usage (from the vulcan-retrieval root): python scratch/cold_rows/lost_zone.py
"""

from pathlib import Path

import numpy as np

G_CGS = 388.73  # WASP-39b surface gravity, as scratch/survey_implications/spot_rows.py
d = np.load(Path("scratch/cold_rows") / "cold_rows.npz")
names = [str(n) for n in d["param_names"]]
th, block, lc = d["theta"], d["block"], d["log_l_cold"]
J = {n: i for i, n in enumerate(names)}


def t100(rows):
    """Return the Guillot temperature, K, at 100 bar of each row of parameters."""
    kap, gam = 10 ** rows[:, J["log10kappa"]], 10 ** rows[:, J["log10gamma"]]
    tau = 100 * 1e6 * kap / G_CGS
    s = 1 / np.sqrt(3)
    fac = 2 / 3 + s * (1 / gam + (gam - 1 / gam) * np.exp(-gam * tau / s))
    return (0.75 * (2 / 3 + tau) * rows[:, J["Tint"]] ** 4 + 0.75 * 0.25 * fac * rows[:, J["Tirr"]] ** 4) ** 0.25


run = th[block == 0]
lost = np.logical_not(np.isfinite(lc[block == 0]))
T = t100(run)
low = run[:, J["lnKzz"]] < 2
edges = [0, 3400, 3700, 4000, 4400, 9000]
print("run's Tint: lost / rows by T(100 bar)")
for a, b in zip(edges[:-1], edges[1:]):
    m = (T >= a) & (T < b)
    print(
        f"  [{a},{b}) K: {int(lost[m].sum())}/{int(m.sum())}   "
        f"of them lnKzz < 2: {int((lost & low)[m].sum())}/{int((m & low).sum())}"
    )
zone = (T >= 3700) & low
print(
    f"zone T(100 bar) >= 3700 K and lnKzz < 2: lost {int(lost[zone].sum())}/{int(zone.sum())}; "
    f"outside it: {int(lost[np.logical_not(zone)].sum())}/{int(np.logical_not(zone).sum())}"
)
for k, lab in ((1, 175), (2, 150), (3, 125), (4, 100)):
    Tk = t100(th[block == k])
    print(
        f"Tint {lab}: T(100 bar) median {np.median(Tk):.0f} K, share >= 3700 K {np.mean(Tk >= 3700):.2f}; "
        f"median at the run's Tint {np.median(T):.0f} K, share {np.mean(T >= 3700):.2f}"
    )
