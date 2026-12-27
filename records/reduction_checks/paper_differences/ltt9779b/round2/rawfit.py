"""Is the paper's white curve minus ours a linear function of something in the raw counts? Cross-validated ridge fits on groups of raw-data features; ours minus a dithered copy as the check that the method can see such things."""
import glob, sys
import h5py, numpy as np
from astropy.io import fits
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
from digit import white
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
U = np.concatenate([fits.getdata(W + f"uncal/jw03231001001_04102_00001-seg00{k}_nrs2_uncal.fits", "SCI").astype(np.float32) for k in (4, 5)])
rows = slice(969 - 895, 969 - 895 + 32); C = "/scratch/imalsky/crds_cache/references/jwst/nirspec/jwst_nirspec_"
S = U - np.nan_to_num(fits.getdata(C + "superbias_0429.fits", "SCI"))
tr = np.load(W + "raw_trace.npy"); off = np.arange(32)[:, None] - np.round(tr)[None, :]
for g in range(7):
    m = np.median(S[:, g], 0); s = 1.4826 * np.median(abs(S[:, g] - m), 0); S[:, g] = np.where(abs(S[:, g] - m) > 5 * s, m, S[:, g])
def curve(arm, name="LCData"):
    p = sorted(glob.glob(W + arm + "/data/inhouse_reductions/LTT9779b/nrs2/Stage4_pub/**/*LCData.h5", recursive=True))[-1]
    with h5py.File(p, "r") as h: t, F, m = h["time"][()], h["data"][()].astype(float), h["mask"][()].astype(bool)
    s = np.nanmedian(F, 1); N = np.where(np.logical_or(m, np.isnan(F)), np.nan, F) / s[:, None]; N = np.where(np.isnan(N), np.nanmean(N, 0)[None], N)
    return t, (N * s[:, None]).sum(0) / s.sum()
def smooth(z, n=9): return np.array([np.median(z[max(0, k - n):k + n + 1], 0) for k in range(len(z))])
t, a = curve("N"); tt, f = white(); i = np.round((tt - t[0]) / np.median(np.diff(t))).astype(int)
hp = lambda y: ((y / np.median(y)) - smooth(y / np.median(y))) * 1e6
ours, paper = hp(a)[i], hp(f); good = (abs(ours) < 800) & (abs(paper) < 800)
targets = {"paper - ours": paper - ours}
for arm in ("D1", "C5", "T5", "XL"): targets[arm + " - ours"] = hp(curve(arm)[1])[i] - ours
c = slice(9, 2040)
feat = {}
ref = np.r_[0:4, 2044:2048]
feat["reference pixels (even, odd, left, right; each readout)"] = np.concatenate([S[:, :, :, [k for k in ref if k % 2 == 0]].mean((2, 3)), S[:, :, :, [k for k in ref if k % 2]].mean((2, 3)), S[:, :, :, 0:4].mean((2, 3)), S[:, :, :, 2044:].mean((2, 3))], 1)
R = S.copy()
for par in (0, 1):
    q = [k for k in ref if k % 2 == par]; R[:, :, :, par::2] -= S[:, :, :, q].mean((2, 3))[:, :, None, None]
on = [np.where((off == k) & (np.arange(2048) > 300) & (np.arange(2048) < 1900), 1.0, 0) for k in range(-12, 13)]
feat["rows about the trace, each readout"] = np.stack([(R * m[None, None]).sum((2, 3)) for m in on], 2).reshape(len(R), -1)
feat["detector rows off the trace, each readout"] = np.stack([(R[:, :, r] * (abs(off[r]) > 8)[None, None]).mean(2) for r in range(32)], 2).reshape(len(R), -1)
blocks = np.array_split(np.arange(300, 1900), 16)
feat["column blocks off the trace, each readout"] = np.stack([(R[:, :, :, b] * (abs(off[:, b]) > 8)[None, None]).mean((2, 3)) for b in blocks], 2).reshape(len(R), -1)
feat["column blocks on the trace, each readout"] = np.stack([(R[:, :, :, b] * (abs(off[:, b]) <= 4)[None, None]).mean((2, 3)) for b in blocks], 2).reshape(len(R), -1)
feat["everything"] = np.concatenate(list(feat.values()), 1)
rng = np.random.default_rng(0); fold = rng.integers(0, 10, good.sum())
for n, X in feat.items():
    X = (X - smooth(X))[i][good]; X = X / X.std(0).clip(1e-9); X = np.clip(X, -6, 6)
    print(f"{n} ({X.shape[1]} terms)")
    for tn, y in targets.items():
        y = np.clip(y[good], -500, 500); best = None
        for lam in (10, 100, 1000, 10000):
            pr = np.zeros(len(y))
            for k in range(10):
                T = fold != k; A = X[T]; pr[fold == k] = X[fold == k] @ np.linalg.solve(A.T @ A + lam * np.eye(A.shape[1]), A.T @ y[T])
            left = (y - pr).std(); best = min(best or (9e9, 0), (left, lam))
        print(f"   {tn:14s} {y.std():6.1f} -> {best[0]:6.1f} ppm (ridge {best[1]})", flush=True)
