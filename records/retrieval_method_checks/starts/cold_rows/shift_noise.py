"""How much of the spot check's s_o shift rests on single rows, and its sampling error over the 200 rows.

Usage (from the vulcan-retrieval root): python scratch/cold_rows/shift_noise.py
"""

from pathlib import Path

import numpy as np

d = np.load(Path("scratch/cold_rows") / "cold_rows.npz")
names = [str(n) for n in d["param_names"]]
b0 = d["block"] == 0
th, lc, lr = d["theta"][b0], d["log_l_cold"][b0], d["log_l_run"][b0]
ok = np.isfinite(lc)
dl = (lc - lr)[ok]
sd = th.std(axis=0)


def wquant(x, w, q=(0.16, 0.5, 0.84)):
    """Return the weighted quantiles q of x with weights w."""
    o = np.argsort(x)
    c = np.cumsum(w[o]) - 0.5 * w[o]
    return np.interp(q, c / w.sum(), x[o])


def shifts(rows, dlog, j):
    """Return the shifts, in sigma, of the 16th, 50th and 84th percentiles of parameter j reweighted by dlog."""
    w = np.exp(dlog - dlog.max())
    return (wquant(rows[:, j], w) - wquant(rows[:, j], np.ones(len(rows)))) / sd[j]


top = np.sort(dl)[::-1][:6]
print(
    "largest L_cold - L_run:",
    np.round(top, 2),
    "| rows below -1:",
    int((dl < -1).sum()),
    "| within 0.1:",
    int((np.abs(dl) < 0.1).sum()),
)
w = np.exp(dl - dl.max())
print(
    f"effective rows {w.sum() ** 2 / (w**2).sum():.0f} of {len(dl)}; "
    f"weight share of the top row {w.max() / w.sum():.2f}, top 3 {np.sort(w)[-3:].sum() / w.sum():.2f}"
)
rng = np.random.default_rng(0)
for name in ("s_o", "lnZ", "c_o", "lnKzz", "Tint"):
    if name not in names:
        continue
    j = names.index(name)
    full = shifts(th[ok], dl, j)
    keep = dl < top[0]
    notop = shifts(th[ok][keep], dl[keep], j)
    clip = shifts(th[ok], np.minimum(dl, 0.0), j)
    boot = np.array([shifts(th[ok][i], dl[i], j) for i in (rng.integers(0, len(dl), len(dl)) for _ in range(2000))])
    print(
        f"{name:6s} q16/50/84 shift {np.round(full, 2)} | without the top row {np.round(notop, 2)} | "
        f"gains capped at 0 {np.round(clip, 2)} | bootstrap sd {np.round(boot.std(axis=0), 2)}"
    )
