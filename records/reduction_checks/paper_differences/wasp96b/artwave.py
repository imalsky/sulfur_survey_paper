"""artwave.py DET [OURS_NPZ]: where in wavelength the record's window-A deficit sits. For five equal column ranges,
the flux-weighted mean of record/ours - 1 (ppm, normalised per column as artmap.py) over cells where the reset-artifact
band is inside the box, and over all cells of the band's integrations (what a light curve sees), integrations 1-65,
with a moving-block bootstrap of integrations (blocks of 5). Default ours: round-2 2.3.0 clipped full visit."""
import sys

import numpy as np
from astropy.io import fits

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = sys.argv[1]
ours = np.load(sys.argv[2] if len(sys.argv) > 2 else f"{P}/scratch/wasp96b_gap/round2/out/nom_{DET}_detclip.npz")["flux"]
h = fits.open(f"{P}/scratch/wasp96b_gap/zen/WASP-96b_Zenodo/Light_Curves/WASP-96_{DET}_box_spectra_fullres.fits")
rec, wave = h[3].data.astype(float), h[1].data.astype(float)
ypos = np.load(f"{P}/scratch/wasp96b_gap/out/raw/{DET}_E.npz")["ypos"]
mx = 62 if DET == "nrs1" else 58
ok = np.isfinite(rec).all(0) & np.isfinite(ours).all(0) & (np.nanmedian(ours, 0) > 0) & (np.nanmedian(rec, 0) > 0)
cols = np.where(ok)[0]
A = np.arange(38, 54) if DET == "nrs1" else np.arange(26, 54)
base = np.setdiff1d(np.r_[np.arange(1, 66), np.arange(141, 152)], np.r_[A, np.arange(140, 152)])
r = rec[:, cols] / ours[:, cols]
r /= np.median(r[base], 0)
w = np.median(ours[:, cols], 0)
inb = np.zeros((rec.shape[0], len(cols)), bool)
for i in range(min(rec.shape[0], mx - 1)):
    jj = i + 1
    r0, r1 = mx - (jj + 2), mx - jj
    yp = ypos[cols]
    inb[i] = (r1 > yp - 4) & (r0 < yp + 4)
I = np.arange(1, 66)
rng = np.random.default_rng(4)
draws = [np.concatenate([np.arange(s, s + 5) for s in rng.choice(I[:-4], size=13)]) for _ in range(300)]
chunks = np.array_split(np.arange(len(cols)), 5)


def stat(idx, ch, band_only):
    num = den = 0.0
    for i in idx:
        m = np.zeros(len(cols), bool)
        m[ch] = True
        if band_only:
            m &= inb[i]
        elif not inb[i][ch].any():
            continue
        num += np.sum((r[i, m] - 1) * w[m])
        den += np.sum(w[m])
    return num / den * 1e6 if den > 0 else np.nan


print(f"{DET}: record/ours - 1 (ppm) by wavelength range, integrations 1-65")
for ch in chunks:
    lo, hi = np.nanmin(wave[cols[ch]]), np.nanmax(wave[cols[ch]])
    b = stat(I, ch, True)
    be = np.nanstd([stat(d, ch, True) for d in draws])
    a = stat(I, ch, False)
    ae = np.nanstd([stat(d, ch, False) for d in draws])
    crossing = [i for i in I if inb[i][ch].any()]
    print(f"  {lo:.3f}-{hi:.3f} um: band cells {b:+7.1f}+-{be:5.1f} | whole columns while the band crosses "
          f"{a:+6.1f}+-{ae:5.1f} | band crosses in integrations {min(crossing) if crossing else '-'}-"
          f"{max(crossing) if crossing else '-'}")
