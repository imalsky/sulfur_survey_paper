"""Step 2d: does integration 443 move the white-light orbit? Least-squares white-light fits (t0, a/R*, inc, rp,
c0, c1 free; ExoTiC-LD white coefficients fixed; Stage 4 white mask; manual_clip [0, 3]) with and without it.
Writes logs/s5_white443.log."""

import glob

import batman
import numpy as np
import xarray as xr
from scipy.optimize import least_squares

import fitlib as F

HERE = F.Path(__file__).resolve().parent
lines = []
for det in ("order1", "order2"):
    d = xr.open_dataset(F.lcfile(det))
    t, f, e = d.time.values, d.flux_white.values.ravel(), d.err_white.values.ravel()
    m = d.mask_white.values.ravel().astype(bool)
    u = d["exotic-ld_quad_white"].values[0]
    o = F.orbit_ours(det)
    lines.append(
        f"{det}: white err at 443 / median {e[443] / np.median(e):.3f}, Stage 4 white mask at 443 {bool(m[443])}"
    )
    for drop in ([], [443]):
        k = F.keep_mask(F.OUR_CLIP) & np.logical_not(m) & np.isfinite(f) & (e > 0)
        k[drop] = False
        tt, ff, ee = t[k], f[k] / np.median(f[k]), e[k] / np.median(f[k])
        tl = tt - tt.mean()
        p = batman.TransitParams()
        p.t0, p.per, p.a, p.inc, p.ecc, p.w = o["t0"], F.PER, o["a"], o["inc"], 0.0, 90.0
        p.rp, p.limb_dark, p.u = 0.144, "quadratic", list(u)
        tm = batman.TransitModel(p, tt)

        def resid(x):
            p.t0, p.a, p.inc, p.rp = x[:4]
            return (ff - tm.light_curve(p) * (x[4] + x[5] * tl)) / ee

        r = least_squares(
            resid,
            [o["t0"], o["a"], o["inc"], 0.144, 1.0, 0.0],
            bounds=([o["t0"] - 0.05, 10, 85, 0.05, 0.9, -1], [o["t0"] + 0.05, 30, 90, 0.25, 1.1, 1]),
            x_scale="jac",
            xtol=1e-12,
            ftol=1e-12,
        )
        cov = np.linalg.inv(r.jac.T @ r.jac) * np.sum(r.fun**2) / (len(ff) - 6)
        s = np.sqrt(np.diag(cov))
        lines.append(
            f"  drop {drop}: a/R* {r.x[1]:.3f} +- {s[1]:.3f}, inc {r.x[2]:.3f} +- {s[2]:.3f}, "
            f"t0 {r.x[0]:.6f} +- {s[0]:.6f}, rp {r.x[3]:.5f}; production a/R* {o['a']:.3f} inc {o['inc']:.3f}"
        )
    d.close()
(HERE / "logs/s5_white443.log").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
