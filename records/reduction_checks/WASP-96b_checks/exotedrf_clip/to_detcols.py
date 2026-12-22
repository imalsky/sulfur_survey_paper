"""Put an s2_exotedrf230.py extraction on detector columns, and add exoTEDRF 2.3.0's Stage 3 clip
(utils.sigma_clip_lightcurves(flux, window=11, thresh=3), stage3.py:1109) as the paper's file would have it.
Also compares it pixel by pixel with the paper's Zenodo fluxes: median-spectrum correlation, flux ratio, white
ratio rms, and how many of the paper's repeated (clipped) pixel positions the clip on this run also replaces.
usage: to_detcols.py IN_NPZ DET   writes IN_NPZ with suffixes _det.npz (unclipped) and _detclip.npz
"""
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

src, DET = sys.argv[1], sys.argv[2]
d = np.load(src)
x0 = int(d["xstart0"])
fl = d["flux"]
full = np.full((fl.shape[0], 2048), np.nan)
full[:, x0:x0 + fl.shape[1]] = fl


def clip(flux, thresh=3, window=11):
    flux_clipped = np.copy(flux)
    flux_filt = median_filter(flux, (window, 1))
    ii = window // 2
    flux_filt[:ii] = np.median(flux_filt[ii:(ii + window)], axis=0)
    flux_filt[-ii:] = np.median(flux_filt[-(ii + 1 + window):-(ii + 1)], axis=0)
    std_dev = np.median(np.abs(0.5 * (flux[0:-2] + flux[2:]) - flux[1:-1]), axis=0)
    std_dev = np.where(std_dev == 0, np.inf, std_dev)
    scale = np.abs(flux - flux_filt) / std_dev
    ii = np.where((scale > thresh))
    flux_clipped[ii] = flux_filt[ii]
    return flux_clipped


# exoTEDRF clips the array it extracted (the slit-frame columns), then writes it
cl = np.full_like(full, np.nan)
cl[:, x0:x0 + fl.shape[1]] = clip(fl)
np.savez(src.replace(".npz", "_det.npz"), flux=full)
np.savez(src.replace(".npz", "_detclip.npz"), flux=cl)
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/zen/WASP-96b_Zenodo/Light_Curves"
pp = fits.getdata(f"{P}/WASP-96_{DET}_box_spectra_fullres.fits", 3).astype(float)
ok = np.all(np.isfinite(pp), 0) & np.all(np.isfinite(full), 0) & (np.median(pp, 0) > 0) & (np.median(full, 0) > 0)
ok[:600 if DET == "nrs1" else 50] = False
ok[-50:] = False
mp, mo = np.median(pp[:, ok], 0), np.median(full[:, ok], 0)
print(f"{DET} xstart0 {x0}, {ok.sum()} columns compared; median-spectrum correlation {np.corrcoef(mp, mo)[0, 1]:.5f}, "
      f"flux ratio paper/this median {np.median(mp / mo):.4f}")
for lab, c in (("unclipped", full), ("clipped", cl)):
    w = (pp[:, ok].sum(1) / c[:, ok].sum(1))
    w = w / np.median(w)
    eq = np.isclose(c[:, ok], pp[:, ok] * np.median(mo / mp), rtol=1e-9, atol=0)
    print(f"  {lab:9s}: white ratio paper/this rms {np.std(w[1:]) * 1e6:6.1f} ppm; "
          f"exactly proportional pixels {eq.mean() * 100:.2f}%")
rep = np.zeros(pp[:, ok].shape, bool)
for k, col in enumerate(pp[:, ok].T):
    _, inv, cnt = np.unique(col, return_inverse=True, return_counts=True)
    rep[:, k] = cnt[inv] > 1
mine = cl[:, ok] != full[:, ok]
print(f"  paper repeated pixels {rep.mean() * 100:.2f}%; this run's clip replaces {mine.mean() * 100:.2f}%; "
      f"of the paper's repeated pixels, this run's clip replaces {mine[rep].mean() * 100:.1f}% "
      f"(chance {mine.mean() * 100:.1f}%)")
