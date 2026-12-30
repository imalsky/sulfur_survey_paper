"""WASP-39b SOSS order 1: per-bin depth change of ours vs the ERS box (kappa_k, w39_soss.csv) against our subtracted
background as a fraction of our box flux (model_background256 summed over our 35-row box, times the fitted per-group
scale slope 5.08 / frame time 5.494 s, over our box flux in the same rate units), against 1/F and against a constant.
usage: soss_bgform.py"""
import numpy as np, pandas as pd
from astropy.io import fits
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
EX = f"{P}/data/inhouse_reductions/WASP-39b_SOSS/exotedrf"
m = np.load(f"{P}/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy")
cen = pd.read_csv(f"{EX}/firstpass/pipeline_outputs_directory/Stage2/jw01366001001_04101_00001_nis_centroids.csv", comment="#")
x = fits.open(f"{EX}/secondpass/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits")
wl = np.nanmedian(0.5 * (x[1].data + x[2].data), 0)
fl = np.nanmedian(x[3].data, 0)
y = cen["ypos o1"].to_numpy()
box = np.abs(np.arange(256)[:, None] - y[None, :]) <= 17
bg = np.nansum(np.where(box, m, 0), 0) * 5.08 / 5.494
s = pd.read_csv(f"{P}/scratch/shared_shift/w39_soss.csv")
edges = np.r_[s.wave.to_numpy()]  # centres; rebuild bins from centre midpoints
lo = np.r_[s.wave[0] - (s.wave[1] - s.wave[0]) / 2, 0.5 * (s.wave[1:].to_numpy() + s.wave[:-1].to_numpy())]
hi = np.r_[lo[1:], s.wave.iloc[-1] + (s.wave.iloc[-1] - s.wave.iloc[-2]) / 2]
bgk = np.array([np.nansum(bg[(wl >= a) & (wl < b)]) for a, b in zip(lo, hi)])
Fk = np.array([np.nansum(fl[(wl >= a) & (wl < b)]) for a, b in zip(lo, hi)])
rel = s.kappa_ppm.to_numpy() / s.d_ers.to_numpy()
erel = s.e_kappa_ppm.to_numpy() / s.d_ers.to_numpy()
w = 1 / erel**2
for name, xx in (("bg/F (fractional background error)", bgk / Fk), ("1/F (constant flux per column, F per column)", 1 / (Fk / np.maximum(1, [((wl >= a) & (wl < b)).sum() for a, b in zip(lo, hi)]))), ("constant", np.ones_like(Fk))):
    a = np.sum(w * xx * rel) / np.sum(w * xx * xx)
    ea = 1 / np.sqrt(np.sum(w * xx * xx))
    print(f"kappa/d = A * {name}: A {a:+.3e} +- {ea:.1e}; chi2 {np.sum(w*(rel-a*xx)**2):.1f} (dof {len(rel)-1})")
print(f"our background / box flux per bin: {np.min(bgk/Fk):.3f}-{np.max(bgk/Fk):.3f} (median {np.median(bgk/Fk):.3f}); "
      f"red quartile (>2.07 um) median {np.median((bgk/Fk)[s.wave>2.07]):.3f}")
