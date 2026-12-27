"""What the paper's white curve minus ours follows, integration by integration: sky level, position, blocks of columns."""
import glob, sys
import h5py, numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
from digit import white
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
tt, f = white()
def smooth(x, n=9): return np.array([np.median(x[max(0, k - n):k + n + 1]) for k in range(len(x))])
def hp(x): return x - smooth(x)
arm = sys.argv[1]; R = W + arm + "/data/inhouse_reductions/LTT9779b/nrs2/"
s = h5py.File(glob.glob(R + "Stage3/**/*SpecData.h5", recursive=True)[-1], "r")
t = s["time"][()]; i = np.round((tt - t[0]) / np.median(np.diff(t))).astype(int)
wv = s["wave_1d"][()]; c = np.flatnonzero((wv >= 3.823) & (wv <= 5.165))
F = s["optspec"][()].astype(float)[:, c]; m = s["optmask"][()][:, c].astype(bool); F[m] = np.nan; med = np.nanmedian(F, 0); F = np.where(np.isnan(F), med, F)
S = s["stdspec"][()].astype(float)[:, c]; S = np.where(np.isnan(S), np.nanmedian(S, 0), S); sky = s["skylev"][()].astype(float)[:, c]; sky = np.where(np.isfinite(sky), sky, np.nanmedian(sky, 0))
tot = med.sum()
a = hp(F.sum(1)[i] / tot) * 1e6; b = hp(f / np.median(f)) * 1e6; d = b - a; g = (abs(a) < 800) & (abs(b) < 800)
print("difference rms", d[g].std().round(1), "| lag-1 autocorr", np.corrcoef(d[:-1], d[1:])[0, 1].round(3))
one = {"sky total": sky.sum(1), "std minus opt": S.sum(1) - F.sum(1), "centroid": s["centroid_y"][()], "width": s["centroid_sy"][()]}
blocks = np.array_split(np.arange(len(c)), 14)
for k, B in enumerate(blocks): one[f"flux block {wv[c[B[0]]]:.2f}-{wv[c[B[-1]]]:.2f}"] = F[:, B].sum(1); one[f"sky block {wv[c[B[0]]]:.2f}-{wv[c[B[-1]]]:.2f}"] = sky[:, B].sum(1)
half = np.arange(len(c)); one["even minus odd columns"] = F[:, half % 2 == 0].sum(1) - F[:, half % 2 == 1].sum(1)
X = {}
for n, y in one.items():
    y = y[i].astype(float); x = hp(y / tot) * 1e6 if n not in ("centroid", "width") else hp(y); X[n] = x
    q = np.corrcoef(x[g], d[g])[0, 1]; print(f"{n:28s} corr with difference {q:+.3f}  slope {q*d[g].std()/x[g].std():+.3f}  own rms {x[g].std():.3g}")
for name, keys in (("flux blocks", [k for k in X if "flux block" in k]), ("sky blocks", [k for k in X if "sky block" in k]), ("everything", list(X))):
    A = np.c_[[X[k][g] for k in keys]].T; co, *_ = np.linalg.lstsq(A, d[g], rcond=None); r = d[g] - A @ co
    print(f"{name}: rms {d[g].std():.1f} -> {r.std():.1f} with {len(keys)} terms", np.round(co, 2)[:16])
