"""Which readouts and rows does the paper's white light curve weigh? Its integration-to-integration scatter fitted with
the raw data's own readout differences and rows. weights.py ARM (the replica to compare with)"""
import glob, sys
import h5py, numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
from digit import white

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
C = "/scratch/imalsky/crds_cache/references/jwst/nirspec/jwst_nirspec_"
U = np.concatenate([fits.getdata(W + f"uncal/jw03231001001_04102_00001-seg00{k}_nrs2_uncal.fits", "SCI").astype(np.float32) for k in (4, 5)])
rows = slice(969 - 895, 969 - 895 + 32)
sb = np.nan_to_num(fits.getdata(C + "superbias_0429.fits", "SCI"))
co = fits.getdata(C + "linearity_0023.fits", "COEFFS")[:, rows]
ldq = fits.getdata(C + "linearity_0023.fits", "DQ")[rows]
un = (ldq & 1048576 > 0) | np.logical_not(np.isfinite(co).all(0))
co = np.where(un, np.array([0, 1, 0, 0, 0.0])[:, None, None], co).astype(np.float32)
S = U - sb; Lc = np.zeros_like(S)
for c in co[::-1]: Lc = Lc * S + c
tr = np.load(W + "raw_trace.npy"); off = np.arange(32)[:, None] - np.round(tr)[None, :]
h = h5py.File(glob.glob(W + sys.argv[1] + "/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*SpecData.h5", recursive=True)[-1], "r")
wv, x, t = h["wave_1d"][()], h["x"][()].astype(int), h["time"][()]
cols = x[(wv >= 3.823) & (wv <= 5.165)]
O = h["optspec"][()].astype(float)[:, (wv >= 3.823) & (wv <= 5.165)]; O = np.where(np.logical_or(h["optmask"][()][:, (wv >= 3.823) & (wv <= 5.165)].astype(bool), np.isnan(O)), np.nan, O)
ours = np.where(np.isnan(O), np.nanmedian(O, 0), O).sum(1)
tt, f = white(); i = np.round((tt - t[0]) / np.median(np.diff(t))).astype(int)


def smooth(z, n=9): return np.array([np.median(z[max(0, k - n):k + n + 1], 0) for k in range(len(z))])
def hp(z): return z - smooth(z)


bgm = abs(np.arange(32)[:, None] - tr[None, :]) > 8
bg = np.nanmedian(np.where(bgm[None, None], Lc, np.nan)[..., cols], 2)          # integration, readout, column
D = np.diff(Lc[..., cols], axis=1)                                              # six readout differences
for g in range(6):
    m = np.median(D[:, g], 0); s = 1.4826 * np.median(abs(D[:, g] - m), 0); D[:, g] = np.where(abs(D[:, g] - m) > 5 * s, m, D[:, g])
dbg = np.diff(bg, axis=1).sum(2)                                                 # background change in each difference
ko = np.arange(-9, 10); Q = np.stack([(D * (off[:, cols] == k)[None, None]).sum((2, 3)) for k in ko], 2)   # integration, difference, row offset
tot = np.median(Q[:, :, abs(ko) <= 4].sum((1, 2)))
b = hp((f / np.median(f))[:, None])[:, 0] * 1e6; a = hp((ours / np.median(ours))[:, None])[i, 0] * 1e6
g = (abs(a) < 800) & (abs(b) < 800)


def fit(name, X, labels):
    X = hp(X / tot)[i] * 1e6
    out = []
    for y in (b, a):
        c, *_ = np.linalg.lstsq(X[g], y[g], rcond=None); r = y[g] - X[g] @ c; cov = np.linalg.inv(X[g].T @ X[g]) * r.var(); out.append((c, np.sqrt(np.diag(cov)), r.std()))
    print(f"\n{name}: left over, paper {out[0][2]:.1f}, ours {out[1][2]:.1f} ppm")
    for k, l in enumerate(labels): print(f"  {l:22s} paper {out[0][0][k]:+6.2f} +- {out[0][1][k]:.2f}   ours {out[1][0][k]:+6.2f} +- {out[1][1][k]:.2f}")
    return out


print("integrations", g.sum(), "ours against paper", (a - b)[g].std().round(1))
ap = Q[:, :, abs(ko) <= 4].sum(2)
fit("readout differences (rows within 4) and their background", np.c_[ap, dbg], [f"difference {k+1}" for k in range(6)] + [f"background {k+1}" for k in range(6)])
fit("rows, all readouts, and background", np.c_[Q.sum(1), dbg.sum(1)], [f"row {k:+d}" for k in ko] + ["background"])
fit("rows and readouts", np.c_[Q.sum(1), ap - ap.mean(1, keepdims=True), dbg], [f"row {k:+d}" for k in ko] + [f"extra difference {k+1}" for k in range(6)] + [f"background {k+1}" for k in range(6)]) if False else None
np.savez(W + "weights.npz", Q=Q, dbg=dbg, ko=ko, a=a, b=b, i=i, g=g)
