"""Is the column excess white up to a bin (native model removed)? And the known patterns, not high-passed, taken to the bins."""
import numpy as np, cl
from colscale import hp
n = np.load(cl.X + "native.npz"); o = np.argsort(n["wl"]); a = np.load(cl.X + "f1_HD189733b.npz"); q = np.load(cl.X + "depth_HD189733b.npz"); w = q["wave"]; r = np.load("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/reweight/resid_F322W2.npz")
d = cl.load("HD189733b"); u = np.isin(d.x, q["x"]); nn = d.F[u] / d.F[u].mean(1)[:, None]; ref = float(d.epf["rp"]) ** 2; P, f0 = cl.filt(d, [np.interp(3.2, d.mid, d.ld[:, k]) for k in (0, 1)], ref)
X = np.stack([f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-d.r1 * (d.t - d.t0start)), 1 - f0], 1); res = nn - nn @ np.linalg.pinv(X).T @ X.T; dof = len(d.t) - 4
Hp = np.array([hp(v, 100) for v in np.eye(len(w))]).T
v = Hp @ (q["full"] - np.interp(w, n["wl"][o], n["base"][o])); rr = Hp @ res
for nb in (1, 2, 4, 8, 16, 32):
    m = len(w) // nb * nb; g = lambda x: x[:m].reshape(-1, nb, *x.shape[1:]).mean(1); tot, noi = g(v).var(), (g(rr) ** 2).sum(1).mean() / dof * (P @ P); e = np.sqrt(2 / (m // nb)) * tot
    print(f"{nb:3d} columns: excess {1e12*(tot-noi):6.0f} +- {1e12*e:5.0f} ppm2; white from single columns {9300/nb:6.0f}")
C, A, y = r["C"], r["A"], r["y"]; Ci = np.linalg.inv(C)
def chi(y, A): z = y - A @ np.linalg.solve(A.T @ Ci @ A, A.T @ Ci @ y); return z @ Ci @ z
tob = lambda v: np.array([np.average(v[(w >= l) & (w < h)], weights=q["counts"][(w >= l) & (w < h)]) for l, h in zip(r["lo"], r["hi"])])
pat = .39 * a["T"] + .29 * a["R"]; s = [chi(y - tob(np.roll(pat, k)), A[:, :1]) for k in range(50, 1450, 10)]; s2 = [chi(y - tob(np.roll(pat, k)), A) for k in range(50, 1450, 10)]
b = tob(pat); print("known patterns in the bins: sd %.1f ppm; chi2 %.1f -> %.1f (shifted %.1f +- %.1f); +12 PCs %.1f -> %.1f (shifted %.1f +- %.1f)" % (b.std() * 1e6, chi(y, A[:, :1]), chi(y - b, A[:, :1]), np.mean(s), np.std(s), chi(y, A), chi(y - b, A), np.mean(s2), np.std(s2)))
for nm, V in (("file", a["T"]), ("ramp", a["R"])):
    t = tob(V)[:, None]
    for l, AA in (("offset", A[:, :1]), ("+12 PCs", A)): G = np.hstack([AA, t]); c = np.linalg.inv(G.T @ Ci @ G); print(f"   bins on the {nm} pattern (sd {t.std()*1e6:.0f} ppm), {l}: slope {(c @ G.T @ Ci @ y)[-1]:+.2f} +- {c[-1,-1]**.5:.2f}")
