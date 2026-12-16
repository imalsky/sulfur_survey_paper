"""Null and power of cold-check statistics on the saved WASP-39b posterior and its measured cold-warm differences.

quantile: the largest shift of a 16th, 50th or 84th percentile over all parameters (the check until now).
mean4: the largest shift of a reweighted mean over the four chemistry parameters (the judged one now).
so_end: the largest shift of the 16th, 50th or 84th percentile of s_o alone.
ess: the share of the certified rows that the reweighting effectively keeps.
Each trial draws 1484 rows by weight with replacement (one dL per distinct row) from the 152 certified differences
of the 200 rows solved cold at the run's own parameters; a share LOST of the distinct rows is lost at random (the
measured 24 % would fail the separate 15 % guard in every trial). A tilt of a sigma in s_o adds a (s_o - mean) / sd.

Usage (from the vulcan-retrieval root): python -I <this file>
"""

import numpy as np

Q = (0.16, 0.5, 0.84)
SCI = ("lnZ", "c_o", "lnKzz", "s_o")
LOST = 0.08
d = np.load("scratch/cold_rows/cold_rows.npz")
post = np.load("scratch/w39_run_check/run_files/nautilus_posterior.npz")
names = [str(n) for n in d["param_names"]]
sci = [names.index(n) for n in SCI]
js = names.index("s_o")
lw = post["log_w"]
w = np.exp(lw - lw.max())
w /= w.sum()
th_all = post["theta"]
mu = w @ th_all
sd = np.sqrt(w @ (th_all - mu) ** 2)
m = (d["block"] == 0) & np.isfinite(d["log_l_cold"])
pool = d["log_l_cold"][m] - d["log_l_run"][m]
print(
    f"dL pool: {len(pool)} certified rows; median |dL| {np.median(np.abs(pool)):.3f}, "
    f"max {pool.max():+.2f}, min {pool.min():+.2f}; lost share {LOST}"
)


def wquant(x, wt):
    """Return the weighted 16th, 50th and 84th percentiles of x."""
    o = np.argsort(x)
    c = np.cumsum(wt[o])
    c = (c - 0.5 * wt[o]) / c[-1]
    return np.interp(Q, c, x[o])


def stats(t, dl):
    """Return the four cold-check statistics (quantile, mean4, so_end, ess) for parameters t and differences dl."""
    ok = np.isfinite(dl)
    t, dl = t[ok], dl[ok]
    rew = np.exp(dl - dl.max())
    one = np.ones(len(t))
    qs = np.array([(wquant(t[:, j], rew) - wquant(t[:, j], one)) / sd[j] for j in range(t.shape[1])])
    mean = np.abs((rew @ t / rew.sum() - t.mean(axis=0)) / sd)
    return np.abs(qs).max(), mean[sci].max(), np.abs(qs[js]).max(), rew.sum() ** 2 / (rew**2).sum() / len(t)


rng = np.random.default_rng(5)
for tilt in (0.0, -0.1, 0.1, -0.2, 0.2):
    out = []
    for _ in range(3000):
        idx = rng.choice(len(w), size=1484, p=w)
        uq, inv = np.unique(idx, return_inverse=True)
        dl_u = pool[rng.integers(0, len(pool), len(uq))]
        dl_u[rng.random(len(uq)) < LOST] = np.nan
        out.append(stats(th_all[idx], dl_u[inv] + tilt * (th_all[idx, js] - mu[js]) / sd[js]))
    q, m4, so, ess = np.array(out).T
    fails = "  ".join(
        f"{name} P(>{lim}) {np.mean(x > lim):.3f}"
        for name, x, lims in (("quantile", q, (0.1,)), ("mean4", m4, (0.1, 0.125)), ("so_end", so, (0.1, 0.125, 0.15)))
        for lim in lims
    )
    both = np.mean((m4 > 0.125) | (so > 0.15))
    print(
        f"tilt {tilt:+.1f}: {fails}  mean4>0.125 or so_end>0.15: {both:.3f} | so_end 99% {np.percentile(so, 99):.3f} | "
        f"ess share 1%/50% {np.percentile(ess, 1):.2f}/{np.median(ess):.2f}"
    )
