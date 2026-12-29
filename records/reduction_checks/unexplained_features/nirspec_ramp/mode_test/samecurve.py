"""Is the leftover after the linearity step one curve of charge on NRS1, whatever the grating and target?

python samecurve.py      (Eureka! python, from the survey folder). Four sets, one correction file. Shortfall of each pair against the last third, by the
column's own accumulated charge (sum over the trace), per block of 32 columns; compared at equal charge.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modes as M  # noqa: E402

edges = np.array([0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48]) * 1e3
for kind in ("lin", "raw"):
    print(kind, ": rate over the rate where the column's summed charge is 40,000 to 60,000 DN, minus 1, %, by summed charge (thousand DN), +- scatter of 8 groups of columns")
    print(" " * 22 + " ".join(f"{(a + b) / 2e3:11.2f}" for a, b in zip(edges[:-1], edges[1:])))
    for tag in ("WASP-107b_G395H_nrs1", "HAT-P-1b_nrs1", "HAT-P-12b_nrs1", "WASP-166b_nrs1"):
        q, y, g, a, keep, sh, _ = M.load(tag)
        f = q[kind][sh < 1e-6].astype(float).mean(0)
        blocks = np.array_split(g, len(g) // 32)
        rows = []
        for c in blocks:
            r = f[:, c].mean(1)
            # charge before the first pair: one reading interval, at the first pair's rate (the reset reading is pair 0's start)
            x = r[0] + np.cumsum(r) - r / 2
            ref = (x > 4e4) & (x < 6e4)
            if ref.sum() < 1:
                continue
            v = r / r[ref].mean() - 1
            i = np.digitize(x, edges) - 1
            rows.append([1e2 * v[i == k].mean() if (i == k).any() else np.nan for k in range(len(edges) - 1)])
        rows = np.array(rows)
        out = []
        for k in range(len(edges) - 1):
            z = [np.nanmean(p) for p in np.array_split(rows[:, k], 8) if np.isfinite(p).any()] if len(rows) else []
            out.append(f"{np.mean(z):+5.2f}+-{np.std(z) / max(len(z), 1) ** 0.5:.2f}" if len(z) > 1 else "     -     ")
        print(f"{tag:22s}" + " ".join(f"{o:>11s}" for o in out), f"({len(rows)} blocks)")
