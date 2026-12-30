"""Our F444W per-integration scatter against Maguire's (Zenodo 22896242) on IDENTICAL bin edges.

Ours: production Stage 3 optimal spectra (optspec, optmask), columns with wave_1d in [lo, hi) of each Maguire bin
summed (a column masked in an integration -> that integration dropped for the bin), first 440 integrations cut (as
scatter_vs_maguire.py). Theirs: the record's spectroscopic light curves, same cut. Scatter: point-to-point
std(diff)/sqrt(2) of the normalised light curve, and a robust version (1.4826 MAD of the diffs / sqrt 2). Also the
sqrt-width scaled comparison of scatter_vs_maguire.py repeated, to show where the 0.994 came from.
Also: ours with each Maguire bin built from our Stage 4 channel grid is not possible (0.04 um grid), so Stage 3 is
used; Stage 4's clipping is emulated by dropping 5-sigma outliers of a 21-point running median in both sources.
usage: maguire_edges.py
"""
import glob

import h5py
import numpy as np
from scipy.ndimage import median_filter

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
S3 = glob.glob(f"{P}/data/inhouse_reductions/HD209458b_F444W/nrcalong/Stage3/*/ap5_bg15/*SpecData.h5")[0]
MAG = (f"{P}/records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload/"
       "light curves/HD209_f444w_Eureka_spectroscopic_light_curves.h5")


def scat(x, clip):
    x = x[np.isfinite(x)]
    x = x / np.median(x)
    if clip:
        r = x - median_filter(x, 21, mode="nearest")
        m = np.abs(r) < 5 * 1.4826 * np.median(np.abs(r))
        x = x[m]
    d = np.diff(x)
    return np.std(d) / np.sqrt(2), 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)


with h5py.File(S3, "r") as h:
    wave = h["wave_1d"][:]
    opt = h["optspec"][:]
    om = h["optmask"][:].astype(bool)
with h5py.File(MAG, "r") as h:
    data, mask = h["data"][:], h["nan_mask"][:].astype(bool)
    lo, hi = h["wave_low"][:], h["wave_hi"][:]
data = np.where(mask, data, np.nan)
opt = np.where(om, np.nan, opt)
cut = slice(440, None)
print(f"S3 {S3.split('/')[-1]}; wave_1d {wave.min():.3f}-{wave.max():.3f}; their bins {len(lo)} {lo.min():.3f}-{hi.max():.3f}")
print("lo hi ncol | ours p2p robust | theirs p2p robust | ratio p2p robust (clipped)")
R = []
for j in range(len(lo)):
    c = (wave >= lo[j]) & (wave < hi[j])
    if c.sum() < 3:
        continue
    ours = opt[cut][:, c].sum(axis=1)  # NaN if any column masked
    a = scat(ours, True)
    b = scat(data[j][cut], True)
    R.append((a[0] / b[0], a[1] / b[1]))
    print(f"{lo[j]:.3f} {hi[j]:.3f} {c.sum():3d} | {a[0]*1e6:7.0f} {a[1]*1e6:7.0f} | {b[0]*1e6:7.0f} {b[1]*1e6:7.0f} | "
          f"{a[0]/b[0]:.3f} {a[1]/b[1]:.3f}")
R = np.array(R)
med = np.median(R, axis=0)
rng = np.random.default_rng(2)
bs = np.array([np.median(R[rng.integers(0, len(R), len(R))], axis=0) for _ in range(2000)])
print(f"median ours/theirs on identical edges over {len(R)} bins: p2p {med[0]:.3f} +- {bs[:,0].std():.3f}, "
      f"robust {med[1]:.3f} +- {bs[:,1].std():.3f} (bootstrap over bins)")
