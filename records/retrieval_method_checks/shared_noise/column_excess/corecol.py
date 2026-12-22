"""Column depths rebuilt from good pixels with the production profile weights, and the excess predicted from the ramp shape."""
import sys, numpy as np, cl
from colscale import hp
p = sys.argv[1]; z = np.load(cl.X + f"grp_{p}.npz"); q = np.load(cl.X + f"depth_{p}.npz"); ref = float(z["ref"]); c0 = np.load(cl.X + f"col_{p}.npz")
xs = q["x"].astype(int); lev, dep, A, B = (np.nan_to_num(z[k][..., xs]) for k in ("level", "dep", "a", "b"))
E = hp(q["full"], 20); med = np.median(q["full"]); F = lev[1, -1] - lev[1, 0]; Fr = lev[0, -1] - lev[0, 0]
# trace row per column, integer, and the 19-row aperture; the profile is the smoothed frame
rows = np.arange(64)[:, None]; core = np.where(F > 0.05 * np.percentile(F, 99.5, axis=0), F, 0)[24:46]
y = np.array([(core[:, i] * np.arange(24, 46)).sum() / core[:, i].sum() for i in range(len(xs))]); y = np.polyval(np.polyfit(xs, y, 3), xs)
ap = np.abs(rows - np.round(y)) <= 9
from scipy.ndimage import median_filter
sm = median_filter(F, size=(1, 15)); bad = (np.abs(F - sm) > 0.25 * np.abs(sm) + 150); bad |= (np.abs(dep[1, -1] - dep[1, 0]) > 0.2 * med * np.abs(F) + 60 + med * np.abs(F))
g = ap & np.logical_not(bad); print(p, "bad pixels in the aperture", (ap & bad).sum(), "of", ap.sum())
P = np.where(g, np.clip(F, 0, None), 0); P = P / P.sum(0); V = np.clip(F, 0, None) + 300.0; wo = P / V; wo /= (P * wo).sum(0)
r = (lev[1, -1] - lev[1, -2]) / np.where(np.abs(lev[1, 1] - lev[1, 0]) > 50, lev[1, 1] - lev[1, 0], np.nan)
r = r - np.nanmedian(np.where(F > 3000, r, np.nan)); r = np.where((F > 1500) & (np.abs(r) < 0.03), np.nan_to_num(r), 0)
for lab, w in (("box", g * 1.0), ("optimal", wo)):
    for u in (0, 1):
        s = lambda X: ((X[u, -1] - X[u, 0]) * w).sum(0)
        e, a, b = (hp(s(X) / s(lev), 20) for X in (dep, A, B)); c = np.mean(a * b)
        pr = hp((w * F * r).sum(0) / (w * F).sum(0), 20); x = pr - pr.mean()
        k = np.abs(x) < 5 * x.std(); out = []
        for t in (e, E):
            yy = t[k] / med; bt = x[k] @ yy / (x[k] @ x[k]); rs = yy - bt * x[k]; out.append(f"slope {bt:+.2f} +- {np.sqrt(rs.var()/(x[k]@x[k])):.2f}, removes {(yy.var()-rs.var())*med**2*1e12:5.0f} ppm2")
        print(f"  {lab:8s} version {u}: hp var {e.var()*1e12:6.0f} (saved {E.var()*1e12:.0f}), constant part {c*1e12:6.0f} ppm2, r with saved {np.corrcoef(e,E)[0,1]:+.2f}; ramp-shape sd {x.std()*100:.2f} %; own: {out[0]}; saved: {out[1]}")
np.savez(cl.X + f"pred_{p}.npz", r=hp((wo * F * r).sum(0) / (wo * F).sum(0), 20), r_full=(wo * F * r).sum(0) / (wo * F).sum(0), wo=wo, y=y, xs=xs)
