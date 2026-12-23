"""WASP-107b without NIRISS: the bins left, where the best saved row misses them, and the good rows' composition."""

import numpy as np
import rows
from rows import fit

run = rows.load(rows.HERE / "spectra")
ok = np.isfinite(run.sig)
wl = run.obs["wl"]
lo, hi = run.obs["wl_lo"], run.obs["wl_hi"]
for g in run.groups:
    k = np.flatnonzero((run.g == g) & ok)
    a, b = np.sort(lo[k]), np.sort(hi[k])
    print(
        g,
        len(k),
        f"{a[0]:.3f}-{b[-1]:.3f}",
        "gaps:",
        [(round(float(p), 3), round(float(q), 3)) for p, q in zip(b[:-1], a[1:]) if q - p > 1e-3],
    )
print("dropped bins", [(g, round(float(a), 3), round(float(b), 3)) for g, a, b, q in zip(run.g, lo, hi, ok) if not q])
for a, b in ((3.9, 4.2), (7.0, 7.8), (8.2, 9.2)):
    k = np.flatnonzero(ok & (wl > a) & (wl < b))
    print(
        f"bins {a}-{b}:",
        [(str(run.g[i]), round(float(lo[i]), 3), round(float(hi[i]), 3), round(run.sig[i] * 1e6)) for i in k],
    )
nn = ok & (run.g != "NIRISS")
c, r = fit(run, nn)
i = int(np.argmin(c))
ri, w, g, s = r[i], wl[nn], run.g[nn], run.sig[nn]
print(
    f"\nno NIRISS best row {i} chi2 {c[i]:.1f}/{nn.sum()}",
    {str(q): f"{(ri[g == q] ** 2).sum():.0f}/{(g == q).sum()}" for q in dict.fromkeys(g)},
)
o = np.argsort(-abs(ri))
print(
    "worst 12:",
    [(str(g[j]), round(float(w[j]), 2), round(float(ri[j]), 1), round(ri[j] * s[j] * 1e6)) for j in o[:12]],
    "they hold",
    (ri[o[:12]] ** 2).sum().round(),
)
ed = [2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.75, 3.9, 4.0, 4.12, 4.3, 4.5, 4.7, 5.0, 5.75, 6.5, 7.0, 7.75, 8.25, 9.0, 10.0]
for a, b in zip(ed, ed[1:]):
    k = (w >= a) & (w < b)
    if k.any():
        mean = np.average(ri[k] * s[k], weights=1 / s[k] ** 2) * 1e6
        names = "/".join(dict.fromkeys(g[k]))
        print(f"  {a:.2f}-{b:.2f} n {k.sum():2d} chi2 {(ri[k] ** 2).sum():5.1f} mean {mean:+5.0f} ppm ({names})")
for q in dict.fromkeys(g):
    z = ri[g == q][np.argsort(w[g == q])]
    print("  neighbour corr", q, round(float((z[1:] * z[:-1]).sum() / (z * z).sum()), 2))
print("subsets:")
for n, u in (
    ("without NIRISS, F322W2", nn & (run.g != "F322W2")),
    ("without NIRISS, NRS1", nn & (run.g != "NRS1")),
    ("without NIRISS, F444W", nn & (run.g != "F444W")),
    ("without NIRISS, MIRI", nn & (run.g != "MIRI")),
    ("F444W+MIRI", np.isin(run.g, ["F444W", "MIRI"]) & ok),
    ("F322W2", ok & (run.g == "F322W2")),
    ("NRS1", ok & (run.g == "NRS1")),
    ("F444W", ok & (run.g == "F444W")),
    ("MIRI", ok & (run.g == "MIRI")),
):
    cc, _ = fit(run, u)
    print(f"   {n:24s} {cc.min():.0f}/{u.sum()}")
z = np.load(rows.HERE / "refit.npz")
for c_, nme in ((3, "free LD"), (1, "Stagger LD")):
    d, s2 = run.d.copy(), run.sig.copy()
    for q in ("NRS1", "F322W2", "F444W"):
        for j in np.flatnonzero(run.g == q):
            k = int(np.argmin(abs(z["lo_" + q] - lo[j]) + abs(z["hi_" + q] - hi[j])))
            R = z["R_" + q]
            d[j] += R[c_, k, 0] - R[0, k, 0]
            s2[j] *= R[c_, k, 1] / R[0, k, 1]
    same, own = fit(run, nn, d)[0].min(), fit(run, nn, d, s2)[0].min()
    print(f"   {nme}: same errors {same:.0f}, own errors {own:.0f} for {nn.sum()}")
P = {k: run.th[:, run.names.index(k)] for k in ("lnZ", "s_o", "c_o", "lnKzz")}
print("\ncomposition of the rows by likelihood (search-run rows, no sampling weights)")


def q3(x, W):
    """Return the weighted 16, 50 and 84 % points."""
    j = np.argsort(x)
    return np.interp([0.16, 0.5, 0.84], np.cumsum(W[j]) / W.sum(), x[j])


al, _ = fit(run, ok)
for n, cc, N in (("with NIRISS", al, ok.sum()), ("without NIRISS", c, nn.sum())):
    for T in (1.0, cc.min() / N, 2 * cc.min() / N):
        W = np.exp(-0.5 * (cc - cc.min()) / T)
        oh, so, co = 10 * np.exp(q3(P["lnZ"], W)), np.exp(q3(P["s_o"], W)), 0.5494 * np.exp(q3(P["c_o"], W))
        ess = W.sum() ** 2 / (W**2).sum()
        print(f"  {n:15s} T {T:.1f} ESS {ess:5.1f} O/H {np.round(oh, 1)} S/O {np.round(so, 2)} C/O {np.round(co, 2)}")
    o = np.argsort(cc)[:30]
    print(
        "     30 best rows, 16/50/84: O/H",
        np.round(10 * np.exp(np.percentile(P["lnZ"][o], [16, 50, 84])), 1),
        "S/O",
        np.round(np.exp(np.percentile(P["s_o"][o], [16, 50, 84])), 2),
        "chi2 to",
        round(cc[o[-1]]),
    )
print(
    "best chi2 without NIRISS, S/O below / above solar:",
    c[P["s_o"] < 0].min().round(1),
    c[P["s_o"] > 0].min().round(1),
    "| O/H below / above 30x:",
    c[P["lnZ"] < np.log(3)].min().round(1),
    c[P["lnZ"] > np.log(3)].min().round(1),
)
