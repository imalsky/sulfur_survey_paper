"""T2 analysis: 0.25 um bin depths from raw-ramp light curves (several group windows) against the Stage 3 standard spectrum, W39b-style one recipe."""
import sys; sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1")
import h5py, numpy as np
from lcfit5 import *
key, npz = sys.argv[1], sys.argv[2]
z = np.load(npz); star = z["star"].astype(float); names = list(z["names"]); rows = z["rows"]
with h5py.File(s3file(key), "r") as f:
    x = f["x"][:]; w = f["wave_1d"][:].astype(float); t = f["time"][:].astype(float)
    std = f["stdspec"][:].astype(float); mk = f["optmask"][:].astype(bool)
wrow = dict(zip(x, w))
wav = np.array([wrow.get(r, np.nan) for r in rows])
fit = Fitter(t, key)
edges = np.arange(5.0, 12.01, 0.25)
def depths(arr, wv):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (wv >= lo) & (wv < hi)
        if s.sum() == 0: out.append((np.nan, np.nan)); continue
        lc = np.nansum(arr[:, s], 1)
        d, e, _ = fit.fit(lc); out.append((d, e))
    return np.array(out)
res = {}
std2 = std.copy(); std2[mk] = np.nan
res["stage3_stdspec"] = depths(std2, w)
for i, n in enumerate(names):
    res[n] = depths(star[:, i, :], wav)
def wm(d, lo, hi):
    c = 0.5 * (edges[:-1] + edges[1:]); s = (c > lo) & (c < hi) & np.isfinite(d[:, 0])
    ww = 1 / d[s, 1]**2; return (d[s, 0] * ww).sum() / ww.sum(), ww.sum()**-0.5
print(f"{key}: contrasts per extraction (inverse-variance means; % of 9-10 um depth) ")
print(f"{'extraction':16s} {'9-10 depth':>10s} {'10-10.5 minus 9-10':>26s} {'10-11 minus 9-10':>26s} {'11-12 minus 9-10':>26s}   5-9 um mean")
for n, d in res.items():
    a, ea = wm(d, 9, 10); b, eb = wm(d, 10, 10.5); c, ec = wm(d, 10, 11); g, eg = wm(d, 11, 12); m, em = wm(d, 5, 9)
    f = lambda v, e: f"{v - a:+7.0f}+-{np.hypot(e, ea):4.0f} ({(v - a) / a * 100:+5.2f}%)"
    print(f"{n:16s} {a:10.0f} {f(b, eb):>26s} {f(c, ec):>26s} {f(g, eg):>26s}   {m:8.0f}")
cen = 0.5 * (edges[:-1] + edges[1:])
print("\nper-bin depths (ppm):  centre " + " ".join(f"{n[:9]:>10s}" for n in res))
for j, c in enumerate(cen):
    if 8.5 <= c <= 12: print(f"{c:6.3f}          " + " ".join(f"{res[n][j,0]:10.0f}" for n in res))
np.save(npz.replace(".npz", "_depths.npy"), np.array([res[n] for n in res]))
