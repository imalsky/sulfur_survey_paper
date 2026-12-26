"""Drift left in MIRI's rate late in the ramp, by wavelength, and whether the planets' spectra show it.

usage, from the survey folder: python <this file> > late_drift.log   (workspace python; after simpler_models.py)
A drift with the charge would leave its pattern in the depths: its amplitude in MIRI minus model is 1 then, 0 if not.
"""

import glob, os, numpy as np

F = np.load("records/reduction_checks/miri_count_rate/mean_ramps.npz")
ed = np.arange(5, 10.01, 0.25)
mid = (ed[1:] + ed[:-1]) / 2
T = {}
for k in [x for x in F.files if x.startswith(("ramp/", "star/")) and len(F[x]) >= 18]:
    R = F[k].astype(float)
    w = F["wl/" + k[5:]] if k.startswith("ramp") else F["wavelength_um"]
    n = len(R)
    x = []
    e = []
    for a, b in zip(ed[:-1], ed[1:]):
        G = np.nanmean(R[:, (w >= a) & (w < b)], 1)
        G = G - G[0]
        r = np.diff(G)[: n - 2]
        S = np.r_[0, G[1 : n - 2]] + r[-1]
        g = np.arange(len(r)) >= 11
        X = np.c_[np.ones(g.sum()), np.log(S[g])]
        q, *_ = np.linalg.lstsq(X, r[g] / r[g].mean(), rcond=None)
        res = r[g] / r[g].mean() - X @ q
        x.append(q[1])
        e.append(res.std(ddof=2) * np.linalg.inv(X.T @ X)[1, 1] ** 0.5)
    T[k] = (np.array(x), np.array(e))
ks = [k for k in T if "HD167060" not in k]
A = np.array([T[k][0] for k in ks])
print("um        ", " ".join(f"{m:5.2f}" for m in mid))
[
    print(f"{k[5:]:10s}", " ".join(f"{100 * v:+5.1f}" for v in T[k][0]), " +- %.1f" % (100 * np.median(T[k][1])))
    for k in T
]
P = np.median(A, 0)
sd = A.std(0, ddof=1) / len(A) ** 0.5
print("median    ", " ".join(f"{100 * v:+5.1f}" for v in P))
print("+-        ", " ".join(f"{100 * v:5.1f}" for v in sd))
print("mean over 5-10 um: %.2f %%" % (100 * P.mean()))
O = "/home/imalsky/VULCAN_Project/vulcan-retrieval/output/survey/"
D = "/scratch/imalsky/unknowns/"
for c in ("hd209458b", "wasp80b", "wasp107b", "wasp39b", "hatp12b"):
    f = D + f"prtfit_{c}.npz"
    if not os.path.exists(f):
        continue
    q = np.load(f)
    o = np.load(O + f"{c}_all_nautilus/observations.npz" if c in ("hd209458b", "wasp80b") else D + f"ck/{c}.obs.npz")
    s = o["sigma"]
    C = o["correlation"] * np.outer(s, s)
    m = q["g"].astype(str) == "MIRI"
    K = np.linalg.inv(C[np.ix_(m, m)])
    y = q["y"][m]
    p = np.interp(q["wl"][m], mid, P) * y
    for kk in [z for z in q.files if len(z) == 4 and z.isdigit()]:
        r = y - q[kk][m]
        U = np.c_[np.ones(m.sum()), p]
        V = np.linalg.inv(U.T @ K @ U)
        b = V @ (U.T @ K @ r)
        r0 = r - (r @ K @ np.ones(m.sum())) / K.sum()
        r1 = r - U @ b
        print(
            f"{c} model {kk}: pattern amplitude {b[1]:+.2f} +- {V[1, 1] ** 0.5:.2f} (1 expected),"
            f" MIRI chi2 {r0 @ K @ r0:.1f} to {r1 @ K @ r1:.1f}; pattern rms {p.std() * 1e6:.0f} ppm"
        )
