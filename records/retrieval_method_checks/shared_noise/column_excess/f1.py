"""F1, F2: column depths rebuilt from the ramps under three linearity treatments, against the saved column depths."""
import sys, numpy as np, cl
from colscale import hp
from scipy.ndimage import median_filter
p = sys.argv[1]; z = np.load(cl.X + f"grc_{p}.npz"); q = np.load(cl.X + f"depth_{p}.npz"); ref = float(z["ref"]); med = np.median(q["full"])
xs = q["x"].astype(int); lev, dep = (np.nan_to_num(z[k][..., xs]) for k in ("level", "dep")); E = hp(q["full"], 20); ex = {"HD189733b": 9300, "HD209458b": 2600}[p]
F = lev[1, -1] - lev[1, 0]; rows = np.arange(64)[:, None]; core = np.where(F > 0.05 * np.percentile(F, 99.5, axis=0), F, 0)[24:46]
y = np.polyval(np.polyfit(xs, [(core[:, i] * np.arange(24, 46)).sum() / core[:, i].sum() for i in range(len(xs))], 3), xs); ap = np.abs(rows - np.round(y)) <= 9
sm = median_filter(F, size=(1, 15)); bad = (np.abs(F - sm) > 0.25 * np.abs(sm) + 150) | (np.abs(dep[1, -1] - dep[1, 0]) > 0.2 * med * np.abs(F) + 60 + med * np.abs(F)); g = ap & np.logical_not(bad)
P = np.where(g, np.clip(F, 0, None), 0); P /= P.sum(0); V = np.clip(F, 0, None) + 300.0; w = P / V; w /= (P * w).sum(0)
D = np.stack([((dep[v, -1] - dep[v, 0]) * w).sum(0) / ((lev[v, -1] - lev[v, 0]) * w).sum(0) + (np.median(q["full"]) - ref) * 0 for v in range(3)]); e = np.stack([hp(v, 20) for v in D]); k = (np.abs(e) < 6 * 1.48 * np.median(np.abs(e), axis=1)[:, None]).all(0)
print(p, "columns", k.sum(), "saved: variance %.0f, excess %d ppm2" % (E[k].var() * 1e12, ex))
for v, lab in enumerate(("no linearity", "per-pixel polynomial", "mean polynomial")): print(f"  {lab:22s} median depth {(ref+np.median(D[v]))*1e6:.0f}; hp variance {e[v][k].var()*1e12:6.0f}; r with saved {np.corrcoef(e[v][k], E[k])[0,1]:.3f}")
t = e[1] - e[2]; print("  the file's pixel scatter changes column depths by %.0f ppm (%.2f %%)" % (t[k].std() * 1e6, t[k].std() / med * 100))
r = (lev[1, -1] - lev[1, -2]) / np.where(np.abs(lev[1, 1] - lev[1, 0]) > 50, lev[1, 1] - lev[1, 0], np.nan); r = r - np.nanmedian(np.where(F > 3000, r, np.nan)); r = np.where((F > 1500) & (np.abs(r) < 0.03), np.nan_to_num(r), 0); pr = hp((w * F * r).sum(0) / (w * F).sum(0), 20) * med
def reg(yy, X, labs):
    X = np.stack(X, 1)[k]; yy = yy[k]; X = X - X.mean(0); yy = yy - yy.mean(); b = np.linalg.solve(X.T @ X, X.T @ yy); rs = yy - X @ b; se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)) * rs.var())
    print("  ", ", ".join(f"{l} {bb:+.2f} +- {s:.2f}" for l, bb, s in zip(labs, b, se)), f"; removes {(yy.var()-rs.var())*1e12:.0f} of {ex} ppm2")
for nm, yy in (("saved depths", E), ("rebuilt, per-pixel polynomial", e[1]), ("rebuilt, mean polynomial", e[2]), ("rebuilt, none", e[0])):
    print("  ", nm); reg(yy, [t], ["on the file's pattern"]); reg(yy, [t, pr], ["file's pattern", "ramp shape"])
T = D[1] - D[2]; R = (w * F * r).sum(0) / (w * F).sum(0) * med
np.savez(cl.X + f"f1_{p}.npz", e=e, t=t, pr=pr, E=E, T=T, R=R)
