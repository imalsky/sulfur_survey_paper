"""SO2-shaped bump at 4.05 um on a planet whose chemistry makes no SO2, as bump.py, with the shape of a constant SO2 amount.  python hot_control.py PLANET"""
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

ROOT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
p = sys.argv[1]
f, z = np.load(ROOT / f"scratch/excess/fresh/{p}.npz"), np.load(ROOT / f"scratch/excess/fresh/gone_{p}.npz")
o = np.load(ROOT / f"output/survey/{p}_all_nautilus/observations.npz")
g, s, y, wl = o["group"].astype(str), o["sigma"], o["depth"], o["wl"]
c = s[:, None] * o["correlation"] * s
for q in dict.fromkeys(g):
    c = c + (600e-6 / 3**0.5) ** 2 * np.outer(g == q, g == q)
m0, mu = z["SO2"], f["mu"][z["use"]]
i = np.linalg.inv(np.linalg.cholesky(c))
prior = 0.5 * (((y - mu) @ i.T) ** 2).sum(1)
k = np.logical_not((o["wl_lo"] >= 3.93) & (o["wl_hi"] <= 4.16))
w = np.linalg.inv(np.linalg.cholesky(c[np.ix_(k, k)]))
l = prior - 0.5 * (((y - m0)[:, k] @ w.T) ** 2).sum(1)
q = np.exp(l - logsumexp(l))
m = q @ m0
ci = np.linalg.inv(c + (m0 - m).T @ (q[:, None] * (m0 - m)))
gases = list(f["gases"].astype(str))
for a in range(len(f["amounts"])):
    e = np.median(f["add"][:, gases.index("SO2"), a], 0)
    top = e[(wl > 3.9) & (wl < 4.2)].max()
    t = np.where((wl > 3.8) & (wl < 4.3), e / top, 0)
    var = 1 / (t @ ci @ t)
    v = var * (t @ ci @ (y - m))
    print(f"{p} shape of SO2 at {f['amounts'][a]:.1e} (peak {top * 1e6:.0f} ppm): bump {v * 1e6:.0f} +- {var**0.5 * 1e6:.0f} ppm, {100 * v / y.mean():.2f} +- {100 * var**0.5 / y.mean():.2f} % of the depth, effective draws {1 / (q**2).sum():.0f}")
