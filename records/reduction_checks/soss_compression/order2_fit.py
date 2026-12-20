"""Order 2 of a synth_1f.py result: dhat - delta = a + b (delta - white2) + c (delta1(x) - white1) per column block.

usage: order2_fit.py F_DIR NPZ LEVEL     LEVEL group or both
delta1(x) is the order-1 depth change injected in the same detector column (0 where order 1 has none there).
"""

import sys
from pathlib import Path

import numpy as np

from analyse import BLOCK, banded, recovered

fdir, path, level = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
z = np.load(path)
amp = float(z["amp"])
f1, f2 = np.load(fdir / "f_order1.npz"), banded(np.load(fdir / "f_order2.npz"), "order2")
d2, de2, w2 = recovered(
    z[f"orig_{level}_order2"],
    z[f"syn_{level}_order2"],
    f2["columns"],
    amp * f2["delta_depth"],
    1 + amp * (f2["f"] - 1),
    keep_all=True,
)
d1, de1, w1 = recovered(
    z[f"orig_{level}_order1"],
    z[f"syn_{level}_order1"],
    f1["columns"],
    amp * f1["delta_depth"],
    1 + amp * (f1["f"] - 1),
    keep_all=True,
)
white1 = np.nansum(w1 * de1) / np.nansum(w1)
map1 = dict(zip(f1["columns"], de1))
x1 = np.array([map1.get(c, np.nan) for c in f2["columns"]])
ok = np.isfinite(d2) & np.isfinite(x1) & (w2 > 0)
d2, de2, w2, x1 = d2[ok], de2[ok], w2[ok], x1[ok]
white2 = np.sum(w2 * de2) / np.sum(w2)
n = d2.size // BLOCK
sl = slice(0, n * BLOCK)
blk = lambda v: v[sl].reshape(n, BLOCK).mean(axis=1)  # noqa: E731
y = blk(d2 - de2)
X = np.column_stack([np.ones(n), blk(de2) - white2, blk(x1) - white1])
coef, *_ = np.linalg.lstsq(X, y, rcond=None)
res = y - X @ coef
err = np.sqrt(np.diag(np.sum(res**2) / (n - 3) * np.linalg.inv(X.T @ X)))
print(
    f"{Path(path).stem} {level} order2 ({d2.size} columns, {n} blocks): white ratio {np.sum(w2 * d2) / np.sum(w2 * de2):.4f}; "
    f"own structure fraction {1 + coef[1]:.4f} +- {err[1]:.4f}; coupling to order-1 departure in the same column "
    f"{coef[2]:+.4f} +- {err[2]:.4f}; offset {coef[0] * 1e6 / amp:+.2f} ppm per unit table; residual rms "
    f"{np.std(res) * 1e6 / amp:.2f} ppm"
)
