"""Does each column's ramp shape predict its depth excess? Box sum of 9+9+1 rows on the trace; g_k in DN."""
import sys, numpy as np, cl
from colscale import hp
p = sys.argv[1]; z = np.load(cl.X + f"grp_{p}.npz"); q = np.load(cl.X + f"depth_{p}.npz"); ref = float(z["ref"])
xs = q["x"].astype(int); lev, dep, A, B = (z[k] for k in ("level", "dep", "a", "b")); ng = lev.shape[1]
im = lev[1, -1] - lev[1, 0]; yy = np.arange(64)[:, None]
c = np.array([(np.clip(im[20:46, x], 0, None) * np.arange(20, 46)).sum() / np.clip(im[20:46, x], 0, None).sum() for x in range(2048)])
c = np.polyval(np.polyfit(xs, c[xs], 3), np.arange(2048)); print("trace row %.2f to %.2f" % (c[xs[0]], c[xs[-1]]))
box = np.abs(yy - np.round(c)[None]) <= 9
def col(I, w=box): return (I * w).sum(-2)[..., xs]
pk = lev[1, :, :, :].max(1)[:, xs]; print("peak-pixel signal by group (DN), median over columns", np.round(np.median(pk, 1)), "raw", np.round(np.median(lev[0].max(1)[:, xs], 1)))
def frac(num, den): return hp(num / den, 20)
E = hp(q["full"], 20)
print("saved column depths: hp sd %.0f ppm" % (E.std() * 1e6))
for v, lab in enumerate(("no linearity step", "with linearity step")):
    L, D, a, b = (col(I[v]) for I in (lev, dep, A, B))
    print(lab)
    pairs = [("last-first", ng - 1, 0)] + [(f"g{k+2}-g{k+1}", k + 1, k) for k in range(ng - 1)] + [("g1 alone", 0, None)]
    for nm, i, j in pairs:
        l = L[i] - (L[j] if j is not None else 0); dd, aa, bb = ((X[i] - (X[j] if j is not None else 0)) / l for X in (D, a, b))
        e = hp(dd, 20); s = np.mean(hp(aa, 20) * hp(bb, 20))
        print(f"   {nm:11s} depth median {(ref+np.median(dd))*1e6:7.0f} ppm; hp sd {e.std()*1e6:5.0f}; half x half {np.sign(s)*abs(s)**.5*1e6:5.0f}; r with the saved column depths {np.corrcoef(e, E)[0,1]:+.2f}")
L = col(lev[1]); r = hp((L[-1] - L[-2]) / (L[1] - L[0]), 20); r1 = hp(L[0] / (L[1] - L[0]), 20)
print("group-ratio pattern sd %.4f, first-group ratio sd %.4f" % (r.std(), r1.std()))
y = E / np.median(q["full"])
for nm, X in (("last/first pair", [r]), ("both", [r, r1])):
    X = np.stack(X, 1); beta, *_ = np.linalg.lstsq(X, y, rcond=None); rr = y - X @ beta; cov = np.linalg.inv(X.T @ X) * rr.var()
    print(f"   excess on {nm}: slopes", np.round(beta, 3), "+-", np.round(np.sqrt(np.diag(cov)), 3), "variance removed %.0f of %.0f ppm2" % ((y.var() - rr.var()) * np.median(q["full"])**2 * 1e12, E.var() * 1e12))
