"""Does the published NRS2 spectrum agree with the paper's own white light curve? Same fit on their white curve, ours, and the flux-weighted spectra."""
import sys; ROOT = sys.argv[1]
sys.path.insert(0, ROOT + "/code/reduction_pipeline")
import compare, least_squares_fit, reduce
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec"); sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
import lib as L, numpy as np
from digit import white, ld, spectra
v = L.our_visit("LTT9779b", "nrs2"); t = v["time"]; n = len(t); tt, f = white()
fl = np.nanmedian(np.where(v["mask"], np.nan, v["flux"]), 1); nm = v["flux"] / fl[:, None]
i = np.round((tt - t[0]) / np.median(np.diff(t))).astype(int); ok = (i >= 0) & (i < n); i, f = i[ok], f[ok]
g = np.isin(np.arange(n), i)
W = np.where(v["mask"], np.nan, nm); fill = np.where(np.isnan(W), np.nanmean(W, 0)[None], W); ours = (fill * fl[:, None]).sum(0) / fl.sum()
theirs = np.full(n, np.nan); theirs[i] = f; both = np.isfinite(theirs) & g; both &= abs(theirs - np.nanmedian(theirs)) < .004
lam = v["wave"]; wt = fl / fl.sum(); u = (np.asarray(v["ld"]) * wt[:, None]).sum(0)
def fit(y): 
    e = np.full(n, 2e-4); m = np.logical_not(both); y = np.where(both, y, 1.0); r = L.fit_channel(t, y, e, m, v["orbit"], u); return r[0] * 1e6, r[1] * 1e6
a, b, d = fit(ours), fit(theirs), fit(np.where(both, theirs, 1) - np.where(both, ours, 1) + ours)
rng = np.random.default_rng(1); print("limb darkening for white", u, "points", both.sum())
print("white depth: ours %.1f +- %.1f, theirs %.1f +- %.1f" % (a + b))
rat = np.where(both, theirs / ours, np.nan); inn = np.zeros(n, bool); h = (t - 60600.8008) * 24; mid = abs(h) < .25; out = both & (abs(h) > .45)
D = []; k = np.flatnonzero(both)
for _ in range(400):  # block bootstrap of the point-by-point difference
    s = np.concatenate([np.arange(q, q + 20) for q in rng.integers(0, len(k) - 20, len(k) // 20)]); s = k[s]; x = (theirs - ours)[s]; hh = h[s]; A = np.c_[abs(hh) < .4, np.ones(len(s)), hh]; D.append(-np.linalg.lstsq(A, x, rcond=None)[0][0] * 1e6)
print("theirs minus ours, same integrations: %.1f +- %.1f ppm" % (b[0] - a[0], np.std(D)))
rep = np.load(ROOT + "/final.npz")["their window 147-1665, glitch out"]
for nme, dd, ee in (("our replica spectrum", rep[0], rep[1]), ("published spectrum", v["d_pub"], v["e_pub"])): print(f"flux-weighted mean of {nme}: {(dd*wt).sum()*1e6:.1f} +- {((ee*wt)**2).sum()**.5*1e6:.1f}; plain mean {dd.mean()*1e6:.1f}")
sp = spectra()
for key in ("main", "opt", "tib", "freeld", "exold"):
    s = sp[key, "nrs2"]; c = (s["lo"] + s["hi"]) / 2; ww = np.interp(c, lam, fl / (v["hi"] - v["lo"])) * (s["hi"] - s["lo"]); inb = (c > 3.82) & (c < 5.17); ww = ww * inb / (ww * inb).sum(); print(f"  {key:7s} flux-weighted mean {(s['d']*ww).sum()*1e6:.1f} +- {((s['e']*ww)**2).sum()**.5*1e6:.1f}, range {s['lo'].min():.3f}-{s['hi'].max():.3f}, bins {len(c)}")
