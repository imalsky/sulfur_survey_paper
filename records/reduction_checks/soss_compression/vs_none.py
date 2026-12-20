"""Per-column change made by each 1/f method in synth_1f.py, against the no-correction control (none.npz).

usage: vs_none.py F_DIR NONE_NPZ NPZ [NPZ ...]
Fits (dhat_method - dhat_none) = a + b (delta - white) over column blocks: b is the method's own pull (b < 0: toward the
white level); prints the white ratio change, b, and the change per wavelength band in ppm per unit table.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from analyse import BLOCK, banded, recovered

fdir = Path(sys.argv[1])
zn = np.load(sys.argv[2])
for path in sys.argv[3:]:
    z = np.load(path)
    amp = float(z["amp"])
    for k in ("order1", "order2"):
        f = banded(np.load(fdir / f"f_{k}.npz"), k)
        fa = 1 + amp * (f["f"] - 1)
        for level in ("group", "both"):
            dm, de, w = recovered(
                z[f"orig_{level}_{k}"], z[f"syn_{level}_{k}"], f["columns"], amp * f["delta_depth"], fa, keep_all=True
            )
            dn, _, _ = recovered(
                zn[f"orig_both_{k}"], zn[f"syn_both_{k}"], f["columns"], amp * f["delta_depth"], fa, keep_all=True
            )
            ok = np.isfinite(dm) & np.isfinite(dn) & (w > 0)
            y, x, ww = (dm - dn)[ok] / amp, de[ok] / amp, w[ok]
            white = np.sum(ww * x) / np.sum(ww)
            n = y.size // BLOCK
            by, bx = y[: n * BLOCK].reshape(n, BLOCK).mean(1), x[: n * BLOCK].reshape(n, BLOCK).mean(1)
            X = np.column_stack([np.ones(n), bx - white])
            c, *_ = np.linalg.lstsq(X, by, rcond=None)
            r = by - X @ c
            e = np.sqrt(np.diag(np.sum(r**2) / (n - 2) * np.linalg.inv(X.T @ X)))
            print(
                f"{Path(path).stem:24s} {level:5s} {k}: pull b {c[1]:+.4f} +- {e[1]:.4f}, offset {c[0] * 1e6:+.2f} ppm, "
                f"white change {np.sum(ww * y) / np.sum(ww * x):+.4f} of the white"
            )
            if level == "both":
                df = pd.DataFrame({"wave": f["wave"][ok], "dep": (x - white) * 1e6, "chg": y * 1e6})
                edges = np.arange(0.85, 2.9, 0.25) if k == "order1" else np.arange(0.63, 0.9, 0.05)
                g = df.groupby(pd.cut(df.wave, edges), observed=True)[["dep", "chg"]].median().round(2)
                print(
                    "    "
                    + "; ".join(
                        f"{iv.left:.2f}-{iv.right:.2f}: dep {r.dep:+.0f} chg {r.chg:+.2f}" for iv, r in g.iterrows()
                    )
                )
