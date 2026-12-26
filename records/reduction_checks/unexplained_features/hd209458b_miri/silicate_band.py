"""HD 209458b's MIRI bins at 8.0-8.75 um against the refits of refit209b.py: size of the leftover and its chance.
silicate_band.py RUN_DIR RESIDUAL_FILES... (observations.npz of the finished run; residual files of one case, ppm)."""
import sys

import numpy as np

o = np.load(sys.argv[1] + "/observations.npz")
w, g, s = o["wl"], o["group"].astype(str), o["sigma"] * 1e6
inv = np.linalg.inv(o["correlation"] * np.outer(s, s))
res = np.array([np.load(f) for f in sys.argv[2:]])  # model minus data
m = np.flatnonzero(g == "MIRI")
print("um     ", np.round(w[m], 3))
print("resid  ", np.round(-res.mean(0)[m]), "data minus model, ppm")
print("error  ", np.round(s[m]))
free = np.stack([(g == "F444W") * 1.0, (g == "MIRI") * 1.0], 1)


def step(r, on):
    a = np.column_stack([free, on])
    cov = np.linalg.inv(a.T @ inv @ a)
    b = cov @ a.T @ inv @ r
    return b[2], np.sqrt(cov[2, 2])


band = ((w > 8.0) & (w < 8.75) & (g == "MIRI")) * 1.0
for f, r in zip(sys.argv[2:], res, strict=True):
    b, e = step(-r, band)
    print(f.split("/")[-1], "8.0-8.75 um higher by %+.0f +- %.0f ppm, delta chi2 %.1f" % (b, e, (b / e) ** 2))
rng = np.random.default_rng(1)
chol = np.linalg.cholesky(o["correlation"] * np.outer(s, s))
size = int(band.sum())
runs = [np.isin(np.arange(len(w)), m[i : i + size]) * 1.0 for i in range(len(m) - size + 1)]
A = np.stack([np.column_stack([free, x]) for x in runs])
P = np.stack([(np.linalg.inv(a.T @ inv @ a) @ a.T @ inv)[2] for a in A])
E = np.sqrt([np.linalg.inv(a.T @ inv @ a)[2, 2] for a in A])
z = np.abs(P @ (chol @ rng.standard_normal((len(w), 20000)))) / E[:, None]
b, e = step(-res.mean(0), band)
print("mean residual: %+.0f +- %.0f ppm; any %d neighbouring MIRI bins reach this in %.1f %% of pure-noise cases" % (b, e, size, 100 * (z.max(0) > abs(b / e)).mean()))
