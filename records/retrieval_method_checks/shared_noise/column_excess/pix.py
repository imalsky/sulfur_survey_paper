"""Pixel-level: depth of each bright pixel against its ramp shape and signal."""
import sys, numpy as np, cl
from colscale import hp
p = sys.argv[1]; z = np.load(cl.X + f"grp_{p}.npz"); q = np.load(cl.X + f"depth_{p}.npz"); ref = float(z["ref"])
xs = q["x"].astype(int); lev, dep, A, B = (z[k][..., xs] for k in ("level", "dep", "a", "b")); ng = lev.shape[1]
E = hp(q["full"], 20); med = np.median(q["full"])
f = lev[1, -1] - lev[1, 0]
def rm(M):  # remove a running median along columns, row by row
    from scipy.ndimage import median_filter
    return M - median_filter(M, size=(1, 41), mode="nearest")
for v in (0, 1):
    F = lev[v, -1] - lev[v, 0]; d = (dep[v, -1] - dep[v, 0]) / F; a = (A[v, -1] - A[v, 0]) / F; b = (B[v, -1] - B[v, 0]) / F
    r = (lev[v, -1] - lev[v, -2]) / (lev[v, 1] - lev[v, 0]); d0, a0, b0, r0 = rm(d), rm(a), rm(b), rm(r)
    print("version", v, "(0 raw, 1 linearised)")
    for lo, hi in ((1000, 3000), (3000, 6000), (6000, 10000), (10000, 15000), (15000, 30000)):
        k = (f > lo) & (f < hi) & np.isfinite(d0 * r0); k &= (np.abs(d0) < 6 * 1.48 * np.median(np.abs(d0[k]))) & (np.abs(r0) < 6 * 1.48 * np.median(np.abs(r0[k])))
        if k.sum() < 200: continue
        s2 = np.mean((a0 * b0)[k]); x = r0[k] - r0[k].mean(); y = d0[k] / med; y = y - y.mean(); bt = x @ y / (x @ x); e = np.sqrt(((y - bt * x) ** 2).mean() / (x @ x))
        print(f"   last-first signal {lo}-{hi} DN: {k.sum():5d} pixels, depth median {(ref+np.median(d[k]))*1e6:6.0f}, scatter {d0[k].std()/med*100:.2f} %, constant part {np.sign(s2)*abs(s2)**.5/med*100:.2f} %, group-ratio sd {x.std()*100:.2f} %, slope {bt:+.3f} +- {e:.3f}, removes {100*(1-((y-bt*x)**2).sum()/(y@y)):.1f} %")
# core sum of good pixels: does it reproduce the saved column depths, and what in it carries the excess?
v = 1; F = lev[1, -1] - lev[1, 0]; D = dep[1, -1] - dep[1, 0]; d0 = rm(D / F); g = (F > 0.02 * F.max(0)) & (np.abs(d0) < 0.15 * med)
prof = np.where(g, F, 0)
for lab, w in (("flux sum", g * 1.0), ("optimal", prof / (np.clip(F, 0, None) / 1.0 + 200))):
    s = lambda X, u: ((X[u, -1] - X[u, 0]) * w).sum(0)
    for u in (0, 1):
        e = hp(s(dep, u) / s(lev, u), 20); aa = hp(s(A, u) / s(lev, u), 20); bb = hp(s(B, u) / s(lev, u), 20); c = np.mean(aa * bb)
        print(f"{lab:9s} version {u}: hp sd {e.std()*1e6:.0f} ppm (saved {E.std()*1e6:.0f}), constant part {np.sign(c)*abs(c)**.5*1e6:.0f}, r with saved {np.corrcoef(e,E)[0,1]:+.2f}")
np.savez(cl.X + f"pix_{p}.npz", d=(dep[1, -1] - dep[1, 0]) / F, F=F, r=(lev[1, -1] - lev[1, -2]) / (lev[1, 1] - lev[1, 0]), xs=xs)
