"""Step 9: is our fitted background star light? Fit the per-bin background light curve (skylev at the trace row) with
the transit shape on our orbit: depth near the planet's means the background follows the star (wings), so a
difference in its subtraction scales the flux and does not dilute the depth.
"""

from pathlib import Path
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib import CLIP, ORBIT, PER, TIME_OFFSET, lcfile  # noqa: E402
import batman  # noqa: E402

d = xr.open_dataset(lcfile())
t = d.time.values[CLIP:] - TIME_OFFSET
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = (
    ORBIT["t0"],
    PER,
    0.1556,
    ORBIT["a"],
    ORBIT["inc"],
    0,
    90,
    "quadratic",
    [0.085, 0.135],
)
shape = batman.TransitModel(p, t).light_curve(p) - 1  # negative in transit, -depth at the bottom
shape = shape / (-shape.min())
tl = t - t.mean()
print(" wave  sky/flux(per px)  sky transit depth (ppm)  +- ")
for i, w in enumerate(d.wavelength.values):
    s = d.skylev.values[i, CLIP:]
    f = d.data.values[i, CLIP:]
    g = np.isfinite(s)
    sn = s[g] / np.median(s[g])
    A = np.c_[np.ones(g.sum()), tl[g], shape[g]]
    c, res, *_ = np.linalg.lstsq(A, sn, rcond=None)
    r = sn - A @ c
    cov = np.linalg.inv(A.T @ A) * np.var(r)
    print(f"{w:5.3f}  {np.median(s[g] / f[g]):.2e}  {-c[2] * 1e6:10.0f}  {np.sqrt(cov[2, 2]) * 1e6:8.0f}")
