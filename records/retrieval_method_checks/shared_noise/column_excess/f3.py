"""Last checks: more ramp-shape terms, the other star's pattern as predictor, and the measured pattern taken to the survey's bins."""
import numpy as np, cl
from colscale import hp
a, b = np.load(cl.X + "f1_HD189733b.npz"), np.load(cl.X + "f1_HD209458b.npz"); q = np.load(cl.X + "depth_HD189733b.npz"); r = np.load("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/reweight/resid_F322W2.npz"); med = .02425
E, k = a["E"], np.isfinite(a["E"]); T = {"file": a["t"], "ramp": a["pr"], "HD 209458b's columns": b["E"] * .02425 / .01458}
def reg(names):
    X = np.stack([T[n] for n in names], 1); X = X - X.mean(0); y = E - E.mean(); B = np.linalg.solve(X.T @ X, X.T @ y); rs = y - X @ B; se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)) * rs.var()); print({n: "%+.2f +- %.2f" % (u, s) for n, u, s in zip(names, B, se)}, "removes %.0f of 9300 ppm2" % ((y.var() - rs.var()) * 1e12)); return X @ B
reg(["file"]); reg(["file", "ramp"]); reg(["HD 209458b's columns"]); m = reg(["file", "ramp", "HD 209458b's columns"])
C, A, y = r["C"], r["A"], r["y"]; Ci = np.linalg.inv(C); w = q["wave"]
def chi(y, A): z = y - A @ np.linalg.solve(A.T @ Ci @ A, A.T @ Ci @ y); return z @ Ci @ z
def tob(v): return np.array([np.average(v[(w >= l) & (w < h)], weights=q["counts"][(w >= l) & (w < h)]) for l, h in zip(r["lo"], r["hi"])])
rng = np.random.default_rng(0)
for lab, pat in (("file + ramp", reg(["file", "ramp"])), ("all three", m)):
    v = tob(pat); null = [chi(y - tob(np.roll(pat, s)), A[:, :1]) for s in range(50, 1400, 10)]
    print(f"{lab}: pattern in the bins sd {v.std()*1e6:.1f} ppm; chi2 {chi(y, A[:, :1]):.1f} -> {chi(y - v, A[:, :1]):.1f} (offset), {chi(y, A):.1f} -> {chi(y - v, A):.1f} (+12 PCs); shifted patterns {np.mean(null):.1f} +- {np.std(null):.1f}")
