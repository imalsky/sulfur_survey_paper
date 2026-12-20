"""Shape of ours - Zhang, Fu - Zhang and ours - Fu: blocks, end bins, and a line in wavelength against a line in the
per-column flux level. F322W2 flux is not monotonic in wavelength, so the two can be told apart here (on F444W
they could not: f444w_slope/logs/s7_shape.log, ours - Zhang +0.0005689 ppm per electron per column per integration).
"""

import glob
from pathlib import Path

import numpy as np
import pandas as pd
from astraeus.xarrayIO import readXR

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[3]
F444_COEF = 0.0005689  # f444w_slope/logs/s7_shape.log, ours - Zhang linear in column flux
b = pd.read_csv(HERE / "logs" / "s1_baseline.csv")
fu = pd.read_csv(HERE / "logs" / "s5_fu.csv")
s = readXR(glob.glob(f"{PAPER}/data/inhouse_reductions/HD189733b_F322W2/nrcalong/Stage4_pub/*/*/*SpecData.h5")[0])
w = s.wave_1d.values
spec = np.nanmedian(s.optspec.values, axis=0)
fl = np.array([np.nanmedian(spec[(w >= lo) & (w < hi)]) for lo, hi in zip(b.wave_low, b.wave_hi)])
ncol = np.array([np.sum((w >= lo) & (w < hi)) for lo, hi in zip(b.wave_low, b.wave_hi)])
sigma = b.sigma_bar.values
ww = 1 / sigma**2
x = b.wave.values - b.wave.values.mean()
pairs = {
    "ours-Z": b.d_emcee.values - b.d_pub.values,
    "Fu-Z": fu.d_fu_rebinned.values - fu.d_zhang.values,
    "Fu(uncorr)-Z": fu.d_fu_uncorrected.values - fu.d_zhang.values,
    "ours-Fu": b.d_emcee.values - fu.d_fu_rebinned.values,
}
tab = pd.DataFrame({"wave": b.wave, "ncol": ncol, "e_per_col_per_int": fl.round(0)})
for k, v in pairs.items():
    tab[k] = (v - np.sum(ww * v) / np.sum(ww)).round(1)
tab["sigma_bar"] = sigma.round(1)
print(tab.to_string())
print("column flux: peak at %.3f um; 2.425 um %.0f, 3.925 um %.0f" % (b.wave[np.argmax(fl)], fl[0], fl[-1]))


def chi(design, y):
    """Weighted least squares; coefficients and chi2/dof."""
    A = design * (1 / sigma)[:, None]
    c, *_ = np.linalg.lstsq(A, y / sigma, rcond=None)
    r = (y - design @ c) / sigma
    return c, np.sum(r**2) / (len(y) - design.shape[1])


one = np.ones_like(x)
fz = (fl - fl.mean()) / fl.std()
for k, v in pairs.items():
    c0, chi0 = chi(one[:, None], v)
    cw, chiw = chi(np.c_[one, x], v)
    cf, chif = chi(np.c_[one, fl], v)
    cb, chib = chi(np.c_[one, x, fz], v)
    print(f"{k:13s} offset only chi2/dof {chi0:.3f}; line in wavelength {cw[1]:+7.2f} ppm/um ({chiw:.3f}); line in "
          f"column flux {cf[1]:+.3e} ppm per e ({chif:.3f}); both: {cb[1]:+7.2f} ppm/um and {cb[2]:+6.1f} ppm per "
          f"flux sd ({chib:.3f})")
pred = F444_COEF * fl
cp, _ = chi(np.c_[one, x], pred)
print("F444W's ours - Zhang flux coefficient applied to F322W2 column flux: predicted slope %+.1f ppm/um (seen %+.1f)"
      % (cp[1], chi(np.c_[one, x], pairs["ours-Z"])[0][1]))
print("blocks of ours - Zhang (ppm, weighted mean after offset):")
v = tab["ours-Z"].values
for lo in np.arange(2.40, 3.95, 0.30):
    m = (b.wave.values >= lo) & (b.wave.values < lo + 0.30)
    print("  %.2f-%.2f um: %+6.1f +- %.1f (%d bins)" % (lo, lo + 0.30, np.sum(ww[m] * v[m]) / np.sum(ww[m]),
                                                     1 / np.sqrt(np.sum(ww[m])), m.sum()))
for name, m in (("without bin 0", np.arange(len(x)) > 0), ("without the 2 bluest", np.arange(len(x)) > 1),
                ("without the 2 reddest", np.arange(len(x)) < len(x) - 2), ("2.6-3.8 um", (b.wave > 2.6) &
                                                                           (b.wave < 3.8))):
    xx = b.wave.values[m] - b.wave.values[m].mean()
    yy = pairs["ours-Z"][m]
    coef, cov = np.polyfit(xx, yy, 1, w=1 / sigma[m], cov="unscaled")
    c2 = np.sum(((yy - np.polyval(coef, xx)) / sigma[m]) ** 2) / (m.sum() - 2)
    print("ours - Zhang slope %-22s %+6.1f +- %.1f (scaled) ppm/um" % (name, coef[0], np.sqrt(cov[0, 0] * c2)))
tab.to_csv(HERE / "logs" / "s7_shape.csv", index=False)
