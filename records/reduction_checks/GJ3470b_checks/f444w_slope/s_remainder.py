"""The remainder after their choices, and why the slope moves with the start trim.

- unscaled and scaled bar slopes of the key cases; the their-LD bar without the rows their LD file holds flat
  (rows 0-2 and 63-71: q1 equal to its neighbours there);
- the early-visit light curve: per 8-bin block, the mean residual (data / base model) of integrations 0-89
  (removed by our trim), 90-149 (kept by us, removed by their Eureka! clip) and 150-377 (pre-ingress),
  from the base fit extrapolated; a chromatic early drift is what makes the slope follow the trim;
- the per-channel c1 (linear trend) of the base fit against wavelength.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
lc = F.load()
prod = F.production()
_, d_pub, e_pub = F.reference()
wave, e_prod = prod.wave.to_numpy(), prod.e.to_numpy()
N = len(wave)
print("case: slope +- unscaled (n) / scaled (n)")
for n in ("base", "ld_theirs", "pegasus_all", "eureka_all", "pegasus_no_trim", "ld_free"):
    c = pd.read_csv(OUT / f"case_{n}.csv")
    s = F.bar_slope(wave, c.d.to_numpy(), e_prod, d_pub, e_pub)
    print(
        f"  {n:16s} {s['slope']:+6.1f} +- {s['slope_err']:.1f} ({abs(s['slope']) / s['slope_err']:.2f}) / "
        f"{s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})"
    )
m = np.ones(N, bool)
m[[0, 1, 2]] = False
m[63:] = False
for n in ("base", "ld_theirs", "pegasus_all"):
    c = pd.read_csv(OUT / f"case_{n}.csv")
    s = F.bar_slope(wave[m], c.d.to_numpy()[m], e_prod[m], d_pub[m], e_pub[m])
    print(f"  {n:16s} bins 3-62 only: {s['slope']:+6.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f})")

t = lc["t"]
print(
    f"\nintegration of BMJD 59886.99403 (orbit.json residual_step, 3.3 sigma): "
    f"{np.argmin(np.abs(t - 59886.99403282998))}; cadence {np.median(np.diff(t)) * 86400:.2f} s"
)
o = F.OURS_ORBIT
t14 = 1.8984 / 24
ing = np.searchsorted(t, o["t0"] - t14 / 2)
print(f"first in-transit integration {ing}; last {np.searchsorted(t, o['t0'] + t14 / 2) - 1} of {len(t)}")
base = pd.read_csv(OUT / "case_base.csv")
U = lc["ld_quad"]
res = np.full((N, len(t)), np.nan)
for ch in range(N):
    f = F.Fitter(lc, ch, U[ch], clips=F.NO_CLIP)
    f.tl = f.t - lc["t"][F.keep_mask(F.OUR_CLIP)].mean()
    v = base.loc[ch]
    model = f.model({"rp": v.rp, "c0": v.c0, "c1": v.c1})
    good = np.isfinite(lc["flux"][ch]) & np.isfinite(lc["err"][ch])
    med = np.nanmedian(lc["flux"][ch][F.keep_mask(F.OUR_CLIP) & good])
    res[ch, good] = (f.f * np.nanmedian(lc["flux"][ch][good]) / med) / model - 1
print("\nmean residual of the base fit (ppm), extrapolated to the trimmed start; blocks of 8 bins:")
print("  block          0-89    90-149  150-377  in-transit  post")
for k in range(N // 8):
    r = np.nanmean(res[8 * k : 8 * k + 8], axis=0)
    seg = [r[0:90], r[90:150], r[150:ing], r[ing : ing + 270], r[ing + 270 :]]
    print(f"  {wave[8 * k]:.3f}-{wave[8 * k + 7]:.3f}  " + "  ".join(f"{1e6 * np.nanmean(s):+7.0f}" for s in seg))
x = wave - wave.mean()
for n in ("base", "trim_theirs_150", "trim_200", "trim_none"):
    c = pd.read_csv(OUT / f"case_{n}.csv")
    coef = np.polyfit(x, c.c1, 1)
    print(f"c1 (per day) {n}: mean {c.c1.mean():+.2e}, trend with wavelength {coef[0]:+.2e} per um")
