"""Which detector columns could make the paper's eight bins noisy: column scatter in our extraction and in the raw counts, for the jumping bins"""
import glob
import h5py, numpy as np
from astropy.io import fits
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
N = np.load(W + "N/final.npz"); w = N["wave"]; r = N["e_pub"] / N["their window 147-1665, glitch out"][1]
rp = r / np.polyval(np.polyfit(w, r, 3, w=1 / (0.03 + abs(r - np.median(r)))), w)
U = np.concatenate([fits.getdata(W + f"uncal/jw03231001001_04102_00001-seg00{k}_nrs2_uncal.fits", "SCI").astype(np.float32) for k in (4, 5)])
D = U[:, 6] - U[:, 0]; tr = np.load(W + "raw_trace.npy"); off = abs(np.arange(32)[:, None] - tr[None, :])
D = D - np.median(np.where((off > 8)[None], D, np.nan), 1, keepdims=True) if False else D - np.nanmedian(np.where((off > 8)[None], D, np.nan), 1, keepdims=True)
med = np.median(D, 0); mad = 1.4826 * np.median(abs(D - med), 0); std = D.std(0)
h = h5py.File(glob.glob(W + "N/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*SpecData.h5", recursive=True)[-1], "r"); wv, x = h["wave_1d"][()], h["x"][()].astype(int); om = h["optmask"][()].astype(bool)
from astropy.io import fits as F2
M = {k: F2.getdata(f"/scratch/imalsky/crds_cache/references/jwst/nirspec/jwst_nirspec_mask_{k}.fits", "DQ")[968:1000] & 1 for k in ("0049", "0073", "0080", "0097")}
extra = np.zeros(70); fl = {k: np.zeros(70) for k in M}; nk = np.zeros(70)
for j in range(70):
    c = x[(wv >= N["lo"][j]) & (wv < N["hi"][j])]; ap = off[:, c] <= 4
    tot = np.median(D[:, :, c][:, ap].sum(1)); ph = (mad[:, c][ap] ** 2).sum() ** .5
    ex = np.sqrt(np.maximum(std[:, c] ** 2 - mad[:, c] ** 2, 0)) * ap; extra[j] = (ex ** 2).sum() ** .5 / ph
    for k in M: fl[k][j] = (M[k][:, c] * ap).sum()
    nk[j] = om[:, (wv >= N["lo"][j]) & (wv < N["hi"][j])].mean()
print("corr of the paper's jumps with: raw outlier noise in the aperture %+.2f; columns our extraction holed %+.2f" % (np.corrcoef(rp, np.minimum(extra, 3))[0, 1], np.corrcoef(rp, nk)[0, 1]), {k: round(float(np.corrcoef(rp, v)[0, 1]), 2) for k, v in fl.items()})
for j in range(70): print(j, round(float(w[j]), 3), "paper %.2f" % rp[j], "raw outlier noise %.2f" % extra[j], "holes %.4f" % nk[j], "bad pixels", {k: int(v[j]) for k, v in fl.items()}, "<<<" if rp[j] > 1.09 else "")
