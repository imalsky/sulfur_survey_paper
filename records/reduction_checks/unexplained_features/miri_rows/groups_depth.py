"""Transit depth from each step between neighbouring groups of the raw MIRI ramps: groups_depth.py VISIT.
A response that falls as charge piles up makes later steps shallower. The out-of-transit ramp itself predicts the bias."""
import json
import sys

import batman
import numpy as np

V = sys.argv[1]
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, R + "/records/reduction_checks/miri_settling")
import lib

np.set_printoptions(linewidth=200, precision=0, suppress=True)
z = np.load(f"/scratch/imalsky/unknowns/bfe/{V}.npz")
t = z["t"].astype(float)
t = t - 2400000.5 if t[0] > 1e6 else t
L = lib.load(V)
W = L["white"]
rows = z["rows"]
wv = L["d"].wave_mid.values if "wave_mid" in L["d"] else L["wave"]
# wavelength of each row block from the Stage 3 wavelength solution
import glob
import h5py
f3 = sorted(glob.glob(f"{R}/data/inhouse_reductions/{V}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]
with h5py.File(f3) as h:
    w1, x1 = h["wave_1d"][:], h["x"][:]
wrow = np.full(256, np.nan)
wrow[x1 - 140] = w1
wb = np.nanmean(wrow.reshape(-1, 8), axis=1)
print("wavelength of blocks", np.round(wb, 2)[:4], np.round(wb, 2)[-4:], w1.shape)
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = W["t0_bmjd"], L["orb"]["per"], W["rp"], W["a_rs"], W["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(L["ldw"])
s = (1 - batman.TransitModel(p, t).light_curve(p)) / W["rp"] ** 2
keep = (t - t[0]) * 24 > 0.5
for c in L["clip"]:
    keep[c[0]:c[1]] = False
x = (t - t.mean()) / np.ptp(t)
r1 = W.get("baseline", {}).get("r1", 20.0) or 20.0
B = np.column_stack([np.ones_like(x), x, np.exp(-r1 * (t - t[0]))])


def depth(y):
    k = keep & np.isfinite(y)
    for _ in range(4):
        A = np.column_stack([B[k], -s[k]])
        b = np.linalg.lstsq(A, y[k], rcond=None)[0]
        res = y - np.column_stack([B, -s]) @ b
        sd = 1.4826 * np.median(np.abs(res[k] - np.median(res[k])))
        k2 = keep & np.isfinite(y) & (np.abs(res) < 4.5 * sd)
        if (k2 == k).all():
            break
        k = k2
    A = np.column_stack([B[k], -s[k]])
    # red-noise factor from 5 min means
    n = max(int(300 / (np.median(np.diff(t)) * 86400)), 2)
    q = res[k][: len(res[k]) // n * n].reshape(-1, n).mean(1)
    beta = max(1.0, q.std() / (res[k].std() / np.sqrt(n)))
    C = np.linalg.inv(A.T @ A) * res[k].var() * beta**2
    out = (s < 1e-12) & k
    m = b[0]
    return 1e6 * b[3] / m, 1e6 * np.sqrt(C[3, 3]) / m, y[out].mean()


ap = z["ap"].astype(float)
ng = ap.shape[1]
steps = np.arange(ng - 1)
if ng > 12:   # merge into 6 parts
    edges = np.linspace(1, ng - 2, 7).astype(int)
else:
    edges = np.arange(0, ng)
print(V, "groups", ng, "edges", edges)
bands = [(5.0, 5.5), (5.5, 6.5), (6.5, 8.0), (8.0, 10.0), (5.0, 10.0)]
for lo, hi in bands:
    sel = (wb >= lo) & (wb < hi)
    for j, nm in ((3, "hw5"), (1, "hw1"), (0, "core")):
        a = ap[:, :, sel, j].sum(-1)
        d, e, f = [], [], []
        for i in range(len(edges) - 1):
            y = (a[:, edges[i + 1]] - a[:, edges[i]]) / (edges[i + 1] - edges[i])
            r = depth(y)
            d.append(r[0]); e.append(r[1]); f.append(r[2])
        d, e, f = map(np.array, (d, e, f))
        # full ramp slope without the first and last group
        g = np.arange(1, ng - 1)
        wts = (g - g.mean()) / ((g - g.mean()) ** 2).sum()
        full = depth(a[:, 1:ng - 1] @ wts)
        use = slice(1, -1) if ng <= 12 else slice(None)
        xx = np.arange(len(d))[use]
        c, cv = np.polyfit(xx - xx.mean(), d[use], 1, w=1 / e[use], cov="unscaled")
        # response predicted if the ramp depends on collected charge only: H(F t)
        out = (s < 1e-12) & keep
        H = np.nanmedian(a[out], axis=0)
        H = H - 0
        dH = np.gradient(H)
        print(f"{lo}-{hi} {nm:4s} depth per step", d, "+-", e, f"| slope/step {c[0]:+.0f}+-{cv[0,0]**0.5:.0f} | full {full[0]:.0f}+-{full[1]:.0f} | rate vs first used step", np.round(f / f[1 if ng <= 12 else 0], 4).tolist())
