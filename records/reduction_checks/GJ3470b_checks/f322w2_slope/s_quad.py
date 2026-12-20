"""A quadratic time term (c2) against the linear baseline: bar statistics of the quad cases, and delta BIC of c2 on
the white light and summed over the channels. Each fit's chi2 is scaled by its linear fit's chi2/dof (the scatter
multiplier's role); delta BIC = (chi2_quad - chi2_lin) / scale + ln n (positive: the extra term is not preferred).
Run run_cases.py for base, ld_theirs, pegasus_all, quad, quad_ld_theirs, quad_pegasus_all first.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
prod = F.production()
_, d_pub, e_pub = F.reference()
wave, e_prod = prod.wave.to_numpy(), prod.e.to_numpy()
print("case               slope +- scaled  n_err  med|r|  fr>2  err ratio (prod) | own LSQ errors: n_err med|r| ratio")
for n in ("base", "quad", "ld_theirs", "quad_ld_theirs", "pegasus_all", "quad_pegasus_all"):
    c = pd.read_csv(OUT / f"case_{n}.csv")
    a = F.bar_slope(wave, c.d.to_numpy(), e_prod, d_pub, e_pub)
    b = F.bar_slope(wave, c.d.to_numpy(), c.e.to_numpy(), d_pub, e_pub)
    print(
        f"{n:18s} {a['slope']:+6.1f} +- {a['slope_err_scaled']:4.1f}  {a['n_sigma']:5.2f}  {a['med_abs']:.3f}  "
        f"{a['frac2']:.2f}  {np.median(e_prod / e_pub):.3f} | {b['n_sigma']:5.2f} {b['med_abs']:.3f} "
        f"{np.median(c.e / e_pub):.3f}"
    )
for lin, quad in (("base", "quad"), ("ld_theirs", "quad_ld_theirs"), ("pegasus_all", "quad_pegasus_all")):
    l, q = pd.read_csv(OUT / f"case_{lin}.csv"), pd.read_csv(OUT / f"case_{quad}.csv")
    scale = l.chi2 / (l.n - 3)
    dbic = (q.chi2 - l.chi2) / scale + np.log(l.n)
    print(
        f"channels, {quad} vs {lin}: delta BIC summed {dbic.sum():+.1f}; per channel median {dbic.median():+.2f}, "
        f"min {dbic.min():+.2f}; channels preferring c2 (delta BIC < 0) {(dbic < 0).sum()}, below -6 {(dbic < -6).sum()}"
    )
# White light: our Stage 4 pub white light curve, our white-light LD, our orbit, our trim.
import glob  # noqa: E402
import xarray as xr  # noqa: E402

d = xr.open_dataset(glob.glob(f"{F.TOP}/nrcalong/Stage4_pub/S4_*/ap9_bg14/*_LCData.h5")[0])
fw, ew = d.flux_white.values.copy().ravel(), d.err_white.values.copy().ravel()
mw = d.mask_white.values.ravel().astype(bool)
fw[mw] = np.nan
ew[mw] = np.nan
uw = d["exotic-ld_quad_white"].values.reshape(-1, 2)[0]
lcw = {"t": d.time.values.copy(), "flux": fw[None, :], "err": ew[None, :], "y": None, "sy": None}
res = {}
for lab, uu in (("our LD", uw), ("their LD at the band mean", F.q_to_u(F.their_ld_file()).mean(0))):
    vl = F.Fitter(lcw, 0, uu).fit()
    vq = F.Fitter(lcw, 0, uu, quad=True).fit()
    scale = vl["chi2"] / (vl["n"] - 3)
    dbic = (vq["chi2"] - vl["chi2"]) / scale + np.log(vl["n"])
    print(
        f"white light ({lab}): chi2/dof linear {scale:.2f}, delta BIC of c2 {dbic:+.2f}, c2 {vq['c2']:+.3e} per day^2, "
        f"depth linear {vl['rp'] ** 2 * 1e6:.0f}, quad {vq['rp'] ** 2 * 1e6:.0f} ppm"
    )
