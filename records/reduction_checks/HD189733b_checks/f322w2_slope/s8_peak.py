"""Does a per-pixel count level describe ours - Zhang in both filters? A residual non-linearity (SPARTA's second ramp
fit, Zhang et al. 2025 Sec. 2, is the leading untested difference, notes.md "HD 189733b F444W slope trace") acts per
pixel, so the peak pixel of the median frame per column is a better proxy than the column sum. One line in peak
counts is fitted to each filter's ours - Zhang (after its offset) and to both together; compared with a line in
wavelength per filter. Also the background level at the trace per bin.
"""

import glob
from pathlib import Path

import numpy as np
import pandas as pd
from astraeus.xarrayIO import readXR

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[3]
RED = PAPER / "data" / "inhouse_reductions"


def per_bin(target, ap, lo, hi):
    """Peak pixel of the median frame (e per integration), column sum and background level, median per bin."""
    s = readXR(glob.glob(f"{RED}/{target}/nrcalong/Stage3/S3_*/{ap}/*SpecData.h5")[0])
    w = s.wave_1d.values
    med = s.medflux.values
    peak = np.nanmax(med, axis=0)
    col = np.nanmedian(s.optspec.values[::50], axis=0)
    sky = np.nanmedian(s.skylev.values[::50], axis=0)
    out = []
    for a, b in zip(lo, hi):
        m = (w >= a) & (w < b)
        out.append((np.nanmedian(peak[m]), np.nanmedian(col[m]), np.nanmedian(sky[m])))
    return np.array(out)


b3 = pd.read_csv(HERE / "logs" / "s1_baseline.csv")
b4 = pd.read_csv(HERE.parent / "f444w_slope" / "logs" / "s1_baseline.csv")
v3 = per_bin("HD189733b_F322W2", "ap9_bg14", b3.wave_low, b3.wave_hi)
v4 = per_bin("HD189733b_F444W", "ap5_bg15", b4.wave - 0.025, b4.wave + 0.025)
sets = []
for name, b, v in (("F322W2", b3, v3), ("F444W", b4, v4)):
    sig = b.sigma_bar.values
    y = b.d_emcee.values - b.d_pub.values
    y = y - np.sum(y / sig**2) / np.sum(1 / sig**2)
    tab = pd.DataFrame(
        {
            "wave": b.wave,
            "peak_e": v[:, 0].round(0),
            "col_e": v[:, 1].round(0),
            "sky_per_px_over_peak": (v[:, 2] / v[:, 0]).round(5),
            "ours-Z": y.round(1),
        }
    )
    print(name)
    print(tab.to_string())
    sets.append((name, b.wave.values, v[:, 0], y, sig))


def wls(design, y, sig):
    """Weighted least squares: coefficients and chi2/dof."""
    c, *_ = np.linalg.lstsq(design / sig[:, None], y / sig, rcond=None)
    return c, np.sum(((y - design @ c) / sig) ** 2) / (len(y) - design.shape[1])


for name, w, pk, y, sig in sets:
    one = np.ones_like(w)
    cw, chw = wls(np.c_[one, w - w.mean()], y, sig)
    cp, chp = wls(np.c_[one, pk], y, sig)
    print(
        f"{name}: line in wavelength {cw[1]:+.2f} ppm/um (chi2/dof {chw:.3f}); line in peak counts {cp[1] * 1e3:+.4f} "
        f"ppm per 1000 e (chi2/dof {chp:.3f}); peak {pk.min():.0f}-{pk.max():.0f} e"
    )
# one peak-count coefficient for both filters, each with its own offset
W = np.concatenate([s[1] for s in sets])
Y = np.concatenate([s[3] for s in sets])
S = np.concatenate([s[4] for s in sets])
P = np.concatenate([s[2] for s in sets])
is3 = np.concatenate([np.ones(len(sets[0][1])), np.zeros(len(sets[1][1]))])
c, ch = wls(np.c_[is3, 1 - is3, P], Y, S)
print(f"both filters, one peak-count line, own offsets: {c[2] * 1e3:+.4f} ppm per 1000 e, chi2/dof {ch:.3f}")
cw, chw = wls(np.c_[is3, 1 - is3, is3 * (W - 3.175), (1 - is3) * (W - 4.425)], Y, S)
print(f"both filters, a line in wavelength each: {cw[2]:+.1f} and {cw[3]:+.1f} ppm/um, chi2/dof {chw:.3f}")
