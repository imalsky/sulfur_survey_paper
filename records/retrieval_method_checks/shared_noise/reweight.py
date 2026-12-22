"""Reweight the finished diagonal run (hd189733b_all) to every error matrix, from its own saved columns and spectra.

Three estimators, from most general to most efficient, each a ratio of new to old likelihood for a saved row:
  plain   the row's own spectrum (2708 rows)
  radius  integrated over lnR0 (Gaussian about its tangent) and the F444W offset
  cloud   also integrated over the cloud's slope and opacity on the saved grid (395 rows)
"""
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import log_ndtr, logsumexp

SN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/"
RUN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks/runs/hd189733b_all_nautilus/"
OFF = 600e-6
G = ("F322W2", "F444W")
s, r, o, v = np.load(RUN + "spectra.npz"), np.load(RUN + "rows.npz"), np.load(RUN + "observations.npz"), np.load(SN + "reweight/versions.npz")
grid = np.load(RUN + "grid.npz")
grp, dep = o["group"].astype(str), o["depth"]
names = [str(k) for k in r["names"]]
idx = [grp == g for g in G]
for g, i in zip(G, idx):
    assert np.allclose(v[f"{g}_wl"], o["wl"][i], atol=1e-4) and np.allclose(v[f"{g}_quoted"], o["sigma"][i], rtol=1e-6)
S_GRID, B_GRID = np.linspace(0, 60e-6, 25), np.geomspace(0.5, 2, 25)


def moments(mu, h, C, i, off):
    """Quadratic moments of one detector at covariance C; ``h`` None: no radius integral."""
    L = np.linalg.cholesky(C)
    W = np.linalg.inv(L)
    a = (dep[i] - mu[..., i]) @ W.T
    ld = np.log(np.diag(L)).sum()
    t = (2.0 * mu[..., i] + h[..., i]) @ W.T if h is not None else None
    u = W.sum(axis=1)
    dot = lambda x, y: np.einsum("...i,...i->...", x, y)
    rr = dot(a, a)
    rt, tt = (dot(a, t), dot(t, t)) if t is not None else (0.0, 0.0)
    if not off:
        return rr, rt, tt, 0.0, 0.0, 0.0, ld
    w = u @ u
    p, q = (a @ u) / w, (t @ u) / w if t is not None else 0.0
    return rr - w * p * p, rt - w * p * q, tt - w * q * q, p, q, w, ld + 0.5 * np.log(w)


def combine(m1, m2, radius):
    rr, rt, tt = (m1[k] + m2[k] for k in range(3))
    dx = rt / tt if radius else 0.0
    out = -0.5 * (rr - rt * dx) - m1[6] - m2[6] - (0.5 * np.log(tt) if radius else 0.0)
    c, sd = m2[3] - dx * m2[4], m2[5] ** -0.5
    hi, lo = log_ndtr((OFF - c) / sd), log_ndtr((-OFF - c) / sd)
    return out + hi + np.log1p(-np.exp(np.minimum(lo - hi, -1e-300)))


def lnl(mu, h, Cs, radius, reduce=None):
    """ln L averaged over each detector's list of covariances (its free error term)."""
    ms = [[moments(mu, h if radius else None, C, i, k == 1) for C in Cs[k]] for k, i in enumerate(idx)]
    out = []
    for a in ms[0]:
        for b in ms[1]:
            x = combine(a, b, radius)
            out.append(x if reduce is None else reduce(x))
    return logsumexp(out, axis=0) - np.log(len(out))


def version(name):
    """Covariance lists [F322W2, F444W] of a version."""
    q = [v[f"{g}_quoted"] for g in G]
    sl, _, extra = name.partition("+")
    if sl == "diagonal":
        C = [np.diag(x**2) for x in q]
    elif sl == "errors only":
        C = [np.diag(np.diag(v[f"{g}_central"])) for g in G]
    elif sl == "correlation only":
        C = [v[f"{g}_central"] * np.outer(x, x) / np.sqrt(np.outer(np.diag(v[f"{g}_central"]), np.diag(v[f"{g}_central"]))) for g, x in zip(G, q)]
    else:
        C = [v[f"{g}_{sl}"] for g in G]
    if extra == "J":
        return [[c + x**2 * np.eye(len(c)) for x in S_GRID] for c in C]
    if extra == "J fixed":  # the medians of the rule's score: 20 and 6 ppm, the package's version
        return [[c + x**2 * np.eye(len(c))] for c, x in zip(C, (20e-6, 6e-6))]
    if extra == "B":
        return [[c * b**2 for b in B_GRID] for c in C]
    return [[c] for c in C]


VERS = ["errors only", "correlation only", "none", "low", "central", "high", "low+J", "central+J", "high+J", "low+B", "central+B", "high+B", "diagonal+J", "low+J fixed", "central+J fixed", "high+J fixed"]
c0 = 0.549  # solar C/O of the baseline (the spec's comment)
par = lambda th: {"C/O": c0 * np.exp(th[:, names.index("c_o")]), "log O/H": th[:, names.index("lnZ")] / np.log(10) + 1,
                  "log S/H": (th[:, names.index("lnZ")] + th[:, names.index("s_o")]) / np.log(10) + 1, "log S/O": th[:, names.index("s_o")] / np.log(10)}


def quant(x, w, p):
    k = np.argsort(x)
    return np.interp(p, np.cumsum(w[k]) - 0.5 * w[k], x[k])


def report(tag, th, iw, base, new, save):
    iw = iw / iw.sum()
    P, rng = par(th), np.random.default_rng(0)
    n = len(iw)
    boot = rng.integers(0, n, (400, n))
    print(f"\n== {tag}: {n} rows, ESS of the control's own rows {1 / (iw**2).sum():.0f}")
    print("control 16/50/84:", "; ".join(f"{k} " + "/".join(f"{x:.3f}" for x in quant(p, iw, (.16, .5, .84))) for k, p in P.items()))
    for nm in VERS:
        w = np.exp(np.log(iw) + new[nm] - base - (new[nm] - base).max())
        lb = np.log(w.sum()) + (new[nm] - base).max()
        w /= w.sum()
        cell = []
        for k, p in P.items():
            m0, sd = iw @ p, np.sqrt(iw @ (p - iw @ p) ** 2)
            m, s1 = w @ p, np.sqrt(w @ (p - w @ p) ** 2)
            bm, bs = [], []
            for j in boot:
                ww, w0 = w[j] / w[j].sum(), iw[j] / iw[j].sum()
                mm, m00 = ww @ p[j], w0 @ p[j]
                bm.append(mm - m00); bs.append(np.sqrt(ww @ (p[j] - mm) ** 2) / np.sqrt(w0 @ (p[j] - m00) ** 2))
            cell.append(f"{k} {(m - m0) / sd:+.2f}+-{np.std(bm) / sd:.2f} x{s1 / sd:.2f}+-{np.std(bs):.2f}")
            save[f"{tag}|{nm}|{k}"] = np.r_[quant(p, w, (.16, .5, .84)), (m - m0) / sd, s1 / sd]
        e = 1 / (w**2).sum()
        cell += [f"P(C/O>0.45) {w @ (P['C/O'] > 0.45):.2f} (was {iw @ (P['C/O'] > 0.45):.3f}), P(S/O<solar) {w @ (P['log S/O'] < 0):.2f} (was {iw @ (P['log S/O'] < 0):.3f}), rows holding it {(P['log S/O'] < 0).sum()}"]
        cell += [f"5 largest weights {np.round(np.sort(w)[::-1][:5], 2)} at log S/O {np.round(P['log S/O'][np.argsort(-w)[:5]], 2)}"]
        save[f"{tag}|{nm}|ess"] = e
        print(f"{nm:17s} ESS {e:5.0f} max w {w.max():.2f} ln Z ratio {lb:+6.1f} | " + " | ".join(cell), flush=True)


save = {}
h = s["dmu"] - 2.0 * s["mu"]
diag = version("diagonal")
b0 = lnl(s["mu"], None, diag, False)
chk = b0 - r["log_l"]
print("diagonal ln L from the saved spectra minus the run's stored ln L: spread %.1e (a constant is dropped)" % np.ptp(chk))
for tag, rad in (("plain", False), ("radius", True)):
    base = lnl(s["mu"], h, diag, rad)
    report(tag, r["theta"], r["iw"], base, {nm: lnl(s["mu"], h, version(nm), rad) for nm in VERS}, save)

# the cloud grid: slopes to the run's 6, opacity in the run's prior
AL, STEP = np.arange(0.0, 6.01, 0.5), 0.12
kb = np.arange(grid["kb"][0], grid["kb"][-1] + 1e-9, STEP)
mu = CubicSpline(grid["al"], CubicSpline(grid["kb"], grid["mu"], axis=2)(kb), axis=1)(AL)
rows = grid["row"]
hg = h[rows][:, None, None, :]
lp = np.log10(3.5 / float(grid["pivot"]))
k35 = kb[None] - AL[:, None] * lp
box = ((k35 >= -7) & (k35 <= 1)).astype(float)
box[:, 0] += np.maximum(kb[0] - (-7 + AL * lp), 0) / STEP
wt = np.where((AL == 0) | (AL == 6), 0.5, 1.0)[:, None] * box
red = lambda x: logsumexp(x, axis=(1, 2), b=np.broadcast_to(wt, x.shape))
new = {}
S_GRID, B_GRID = S_GRID[::3], B_GRID[::3]
hg = np.broadcast_to(hg, mu.shape)
base = lnl(mu, hg, diag, True, red)
for nm in VERS:
    new[nm] = lnl(mu, hg, version(nm), True, red)
report("cloud", grid["theta"], grid["count"].astype(float), base, new, save)
np.savez(SN + "reweight/results.npz", **save)
