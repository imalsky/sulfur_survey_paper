"""The background (after the GJ 3470b s_remainder_bg.py, itself the HD 189733b s9_bg.py test): fit each bin's
Stage 4 background light curve (skylev) with the transit shape; a depth near the planet's means the subtracted
background is mostly the star's wings, which bounds what a background difference between reductions can do to the
slope. Writes logs/s_bg.log (stdout) and logs/bg_bins.csv.
"""

from pathlib import Path
import sys

import batman
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
DEPTH = 20600.0  # ppm, the band's mean depth
prod = F.production()
_, d_pub, e_pub = F.reference()
wave, e_prod = prod.wave.to_numpy(), prod.e.to_numpy()
sig = np.hypot(e_prod, e_pub)
lc = F.load()
k = F.keep_mask(F.OUR_CLIP)
t = lc["t"][k]
p = batman.TransitParams()
o = F.OURS_ORBIT
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.limb_dark, p.u = (
    o["t0"],
    o["per"],
    F.RP0,
    o["a"],
    o["inc"],
    0.0,
    90.0,
    "quadratic",
    [0.11, 0.2],
)
shape = batman.TransitModel(p, t).light_curve(p) - 1
shape = shape / (-shape.min())
tl = t - t.mean()
rows = []
for i in range(len(wave)):
    s = lc["sky"][i, k]
    f = lc["flux"][i, k]
    g = np.isfinite(s) & np.isfinite(f)
    sn = s[g] / np.median(s[g])
    A = np.c_[np.ones(g.sum()), tl[g], shape[g]]
    c, *_ = np.linalg.lstsq(A, sn, rcond=None)
    r = sn - A @ c
    cov = np.linalg.inv(A.T @ A) * np.var(r)
    rows.append(
        {
            "wave": wave[i],
            "sky_over_flux": np.median(s[g] / f[g]),
            "sky_depth_ppm": -c[2] * 1e6,
            "sky_depth_err": np.sqrt(cov[2, 2]) * 1e6,
        }
    )
b = pd.DataFrame(rows)
b.to_csv(OUT / "bg_bins.csv", index=False)
for k0 in range(0, 100, 10):
    m = slice(k0, k0 + 10)
    print(
        f"  {wave[m][0]:.3f}-{wave[m][-1]:.3f}: skylev/flux {b.sky_over_flux[m].median():.2e}, sky transit depth "
        f"{b.sky_depth_ppm[m].median():+8.0f} +- {b.sky_depth_err[m].median() / np.sqrt(10):.0f} ppm"
    )
# A non-stellar background of fraction x of skylev left in the flux by one reduction dilutes the depth by
# depth * x * skylev/flux (skylev is per pixel; our aperture spans 2 spec_hw + 1 = 19 rows).
ratio19 = 19 * b.sky_over_flux.to_numpy()
dil = DEPTH * ratio19
full = F.fixed_slope(wave, -dil, sig)
print(
    f"whole-aperture background / flux: {ratio19.min():.2e} to {ratio19.max():.2e}; if all of it were non-stellar "
    f"and left in by one reduction, the depth would move by {dil.min():.1f} to {dil.max():.1f} ppm, slope "
    f"{full:+.1f} ppm/um [E]"
)
fr = -b.sky_depth_ppm.to_numpy() / DEPTH
fe = b.sky_depth_err.to_numpy() / DEPTH
wf = 1 / fe**2
mf, mfe = np.sum(wf * fr) / np.sum(wf), 1 / np.sqrt(np.sum(wf))
ns = 1 - mf
print(
    f"sky transit depth / planet depth, weighted: {mf:.3f} +- {mfe:.3f}; non-stellar fraction {ns:+.3f}; "
    f"2-sigma upper bound {max(ns, 0) + 2 * mfe:.3f} -> slope bound {(max(ns, 0) + 2 * mfe) * abs(full):.1f} ppm/um [E]"
)
