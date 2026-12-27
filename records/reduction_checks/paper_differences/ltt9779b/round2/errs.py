"""The paper's error bars against ours, bin by bin: which bins jump, whether kept bad columns or missed outliers make them jump, and what those bins do to the tilt. errs.py ARM"""
import glob, sys
ROOT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/" + sys.argv[1]
sys.path.insert(0, ROOT + "/code/reduction_pipeline")
import compare, least_squares_fit, reduce  # noqa: F401
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import h5py, lib as L, numpy as np
v = L.our_visit("LTT9779b", "nrs2"); n = len(v["time"]); k = np.arange(n)
out = (k < 147) | (k > 1665) | np.isin(k, [856, 857])
h = h5py.File(glob.glob(ROOT + "/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*SpecData.h5", recursive=True)[-1], "r")
wv, x = h["wave_1d"][()], h["x"][()].astype(int); F0 = h["optspec"][()].astype(float); m = h["optmask"][()].astype(bool) | np.logical_not(np.isfinite(F0))
med = np.nanmedian(np.where(m, np.nan, F0), 0); fill = np.where(m, med[None], F0); zero = np.where(m, 0, F0)
bad = [160,161,162,357,358,359,369,370,371,662,663,664,710,711,712,713,714,873,874,875,916,917,918,1109,1110,1111,1611,1612,1613,1614,1615,1647,1648,1649,1974,1975,1976,2013,2014,2015,2016,2017,2037,2038,2039]
w, pub, ep = v["wave"], v["d_pub"], v["e_pub"]
ref = np.load(ROOT + "/final.npz")["their window 147-1665, glitch out"]
def smooth(r): return r / np.polyval(np.polyfit(w, r, 3, w=1 / (0.03 + abs(r - np.median(r)))), w)
rp = smooth(ep / ref[1])
def fit(F, usemask, clip, name):
    ok = np.isfinite(med) & (med > 0) & (np.logical_not(np.isin(x, bad)) if usemask else True)
    B = np.array([F[:, (wv >= a) & (wv < b) & ok].sum(1) for a, b in zip(v["lo"], v["hi"])])
    r = B / np.median(B, 1)[:, None]; q = np.array([np.median(r[:, max(0, j - 15):j + 16], 1) for j in range(n)]).T
    s = 1.4826 * np.median(abs(r - q), 1)[:, None]
    M = out[None] | ((abs(r - q) > clip * s) if clip else False)
    d, e = L.fit_all(v["time"], B, np.sqrt(abs(B)), np.broadcast_to(M, B.shape).copy(), v["orbit"], v["ld"])[:2]
    y = (d - pub) * 1e6; p, C = np.polyfit(w, y, 1, w=1e-6 / np.hypot(e, ep), cov=True); q2 = smooth(e / ref[1])
    print(f"{name:52s} slope {p[0]:+6.1f} +- {C[0,0]**.5:4.1f}, rms {(y-np.polyval(p,w)).std():5.1f}; own error jumps {q2.std():.3f}, corr with the paper's jumps {np.corrcoef(q2, rp)[0,1]:+.2f}", flush=True)
    return d, e
fit(fill, True, 7, "masked columns out, holes filled, 7 sigma"); fit(fill, False, 7, "every column, holes filled, 7 sigma")
fit(zero, False, 7, "every column, holes left as zero, 7 sigma"); fit(zero, False, 0, "every column, holes left as zero, no clip"); fit(zero, True, 0, "masked columns out, holes zero, no clip"); fit(fill, False, 0, "every column, holes filled, no clip")
y = (ref[0] - pub) * 1e6; e = np.hypot(ref[1], ep) * 1e6; J = rp > 1.09; notJ = np.logical_not(J)
print("bins that jump:", [(int(i), round(float(w[i]), 3), round(float(rp[i]), 2), round(float(y[i]))) for i in np.flatnonzero(J)])
print("rms of depth difference: jumping bins", y[J].std().round(1), " others", y[notJ].std().round(1), "| corr |difference| with jump", np.corrcoef(abs(y), rp)[0, 1].round(2))
for nm, g in (("all", np.ones(70, bool)), ("without the jumping bins", notJ)):
    p, C = np.polyfit(w[g], y[g], 1, w=1 / e[g], cov=True); print(f"slope {nm}: {p[0]:+.1f} +- {C[0,0]**.5:.1f} ({abs(p[0])/C[0,0]**.5:.2f})")
