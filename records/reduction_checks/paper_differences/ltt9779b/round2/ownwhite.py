"""The pipeline's own white light curve (flux_white) against the paper's, and other ways to add the columns up."""
import glob, sys
import h5py, numpy as np
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
from digit import white
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"
tt, f = white()
def smooth(x, n=9): return np.array([np.median(x[max(0, k - n):k + n + 1]) for k in range(len(x))])
def hp(x): x = x / np.median(x); return (x - smooth(x)) * 1e6
for arm in sys.argv[1:]:
    R = W + arm + "/data/inhouse_reductions/LTT9779b/nrs2/"
    h = h5py.File(sorted(glob.glob(R + "Stage4_pub/**/*LCData.h5", recursive=True))[-1], "r")
    t = h["time"][()]; i = np.round((tt - t[0]) / np.median(np.diff(t))).astype(int)
    rf = hp(f)
    def show(n, y):
        a = hp(y[i]); g = (abs(a) < 800) & (abs(rf) < 800); print(f"{arm} {n:44s} rms {(a-rf)[g].std():.1f} corr {np.corrcoef(a[g], rf[g])[0,1]:.3f}")
    print([k for k in h.keys()])
    if "flux_white" in h: show("flux_white", h["flux_white"][()].ravel().astype(float))
    p = glob.glob(R + "Stage3/**/*SpecData.h5", recursive=True)
    if not p: continue
    s = h5py.File(p[-1], "r"); print([k for k in s.keys()])
    wv = s["wave_1d"][()] if "wave_1d" in s else None
    c = (wv >= 3.823) & (wv <= 5.165)
    for k in ("optspec", "stdspec"):
        F = s[k][()].astype(float)[:, c]; m = s["optmask"][()][:, c].astype(bool) if k == "optspec" and "optmask" in s else np.isnan(F)
        F[m] = np.nan; med = np.nanmedian(F, 0)
        show(k + ", nansum", np.nansum(F, 1))
        show(k + ", holes filled", np.nansum(np.where(np.isnan(F), med, F), 1))
        bad = np.nanstd(np.diff(F, axis=0), 0) / np.sqrt(np.abs(med)); show(k + ", median of normalised columns", np.nanmedian(F / med, 1))
        v = np.nanvar(np.diff(F / med, axis=0), 0); show(k + ", inverse-variance columns", np.nansum(np.where(np.isnan(F), 1, F / med) / v, 1))
