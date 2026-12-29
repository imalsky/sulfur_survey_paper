"""Shortfall along the ramp before and after jwst's linearity step. python linearity.py (Eureka! python, from the survey folder)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "row_test"))
from implied import nbr  # noqa: E402
for v in ("WASP-107b_G395H", "HAT-P-1b"):
    for d in ("nrs1", "nrs2"):
        q = np.load(f"/scratch/imalsky/unknowns/nir/{v}_{d}.npz")
        o = nbr.setup(f"{v}_{d}")[3] < 1e-6
        g = np.flatnonzero(q["good"])
        g = np.setdiff1d(g[(g > 560) | (d == "nrs2")], [621, 929, 993, 1509])
        for k in ("raw", "lin"):
            f = q[k][o].astype(float).mean(0)[:, g].sum(1)
            print(v, d, k, "first pairs over last six, %:", ((f / f[-6:].mean() - 1) * 100).round(2)[::2])
