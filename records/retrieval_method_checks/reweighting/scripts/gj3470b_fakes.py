"""Is GJ 3470b's pile-up at the metallicity prior top a measurement? A flat line, the likelihood over O/H, and fake spectra.

    python gj3470b_fakes.py

Same test as toi1130b_fakes.py: a fake is a row's exactly mixed spectrum plus noise of the errors in use, that row left out.
"""
from pathlib import Path

import numpy as np

import combined as K
import spots as S

NAME, TOP = "gj3470b_all_nautilus", 0.05  # the edge region: the top 5 % of the ln Z prior (above 200 x solar)
MIN_ESS, N_NOISE, N_ENS = 25, 60, 400
run = S.Run(NAME)
x = np.load(S.HERE / "exact/out" / f"{NAME}.npz")
n, one = len(run.mu), np.ones(len(run.d))
old = run.fixed(one)
run.mu, run.h = x["mu"][:n], (x["dmu"] - 2 * x["mu"])[:n]
run.d, run.sig = K.new_spectra(run, Path("newdata/gj3470b"))
base = run.fixed(one)
norm = lambda lw: np.exp(lw - lw.max()) / np.exp(lw - lw.max()).sum()  # noqa: E731
iw = norm(np.log(run.iw) + base - old)
col = lambda k: run.th[:, run.names.index(k)]  # noqa: E731
lnz = col("lnZ")
oh, so = 10 * np.exp(lnz), np.exp(col("s_o"))
edge = lnz > np.log(30) - TOP * np.log(3000)
pile = lambda w: w[edge].sum() / TOP  # noqa: E731
ess = lambda w: 1 / (w**2).sum()  # noqa: E731


def q(v, w, p):
    o = np.argsort(v)
    return np.interp(p, np.cumsum(w[o]) - w[o] / 2, v[o])


chi = 0.0
for g in run.groups:
    m, w = run.g == g, 1 / run.sig[run.g == g] ** 2
    chi += (w * (run.d[m] - np.average(run.d[m], weights=w)) ** 2).sum()
r, best = None, np.argmax(base)
print(f"flat line per group: chi-square {chi:.1f} for {len(run.d)} bins")
eps = run.fixed(one)
res = []
for g in run.groups:  # the best row's own chi-square, offset and radius free
    m = run.g == g
    w = 1 / run.sig[m] ** 2
    d = run.d[m] - run.mu[best, m]
    res.append((w * (d - np.average(d, weights=w)) ** 2).sum())
print(f"best row, one constant per group: chi-square {sum(res):.1f}")
print("data: ESS %.0f, pile-up %.1f x the prior, O/H 16/50/84 %s, 5 %% %.1f; S/O 16/50/84 %s" % (ess(iw), pile(iw), np.round(q(oh, iw, (0.16, 0.5, 0.84)), 1), q(oh, iw, 0.05), np.round(q(so, iw, (0.16, 0.5, 0.84)), 2)))
e = np.linspace(np.log(0.01), np.log(30), 9)
print("best ln L by O/H:", "  ".join(f"{10 * np.exp(a):.1f}-{10 * np.exp(b):.0f}: {base[(lnz >= a) & (lnz < b)].max() - base.max():.1f}" if np.any((lnz >= a) & (lnz < b)) else f"{10 * np.exp(a):.1f}-: none" for a, b in zip(e[:-1], e[1:])))
d0, rng = run.d.copy(), np.random.default_rng(5)


def fake(j):
    run.d = run.mu[j] + rng.normal(0, run.sig)
    lw = np.log(iw) + run.fixed(one) - base
    run.d = d0
    lw[j] = -np.inf
    return norm(lw)


co = 0.5493 * np.exp(col("c_o"))
for z in (250, 150, 80, 40, 20, 10, 3):
    j = np.argmin((np.log10(oh / z) / 0.1) ** 2 + ((co - 0.55) / 0.1) ** 2 + (np.log10(so) / 0.3) ** 2)
    ps = [(pile(w), q(oh, w, 0.05)) for w in (fake(j) for _ in range(N_NOISE)) if ess(w) >= MIN_ESS]
    if ps:
        a, b = np.array(ps).T
        print(f"truth O/H {oh[j]:6.1f} C/O {co[j]:.2f} S/O {so[j]:.2f}: usable {len(ps)}/{N_NOISE}; pile-up as strong as the data in {np.mean(a >= pile(iw)):.2f}; 5 % O/H bound as high as the data's in {np.mean(b >= q(oh, iw, 0.05)):.2f}")
    else:
        print(f"truth O/H {oh[j]:6.1f}: no usable fake")
hold, strong, tr = [], [], []
for j in rng.choice(n, N_ENS, p=iw):
    w = fake(j)
    if ess(w) >= MIN_ESS:
        lo, hi = q(oh, w, (0.16, 0.84))
        hold.append(lo <= oh[j] <= hi), strong.append(pile(w) >= pile(iw)), tr.append(oh[j])
tr, strong = np.array(tr), np.array(strong)
print(f"ensemble {len(hold)}/{N_ENS} usable, 16-84 % range holds the truth in {np.mean(hold):.2f}")
for a, b in ((0, 50), (50, 100), (100, 200), (200, 301)):
    m = (tr >= a) & (tr < b)
    print(f"  true O/H {a}-{b}: as strong a pile-up in {strong[m].mean() if m.any() else np.nan:.2f} of {m.sum()}")
