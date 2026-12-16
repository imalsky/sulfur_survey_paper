"""Null and power of two cold-check statistics on the saved WASP-39b posterior and its measured cold-warm differences.

quantile: the largest shift of a 16th, 50th or 84th percentile over all parameters (the check until now).
mean: the largest shift of a reweighted mean, over the four science parameters or over all of them.
Each trial draws 1484 rows by weight with replacement (one dL per distinct row), from the 200 rows solved cold at the
run's own parameters, lost rows included. A tilt of a sigma in s_o adds a (s_o - mean) / sd to dL.

Usage (from the vulcan-retrieval root): python -I <this file>
"""
import numpy as np

Q = (0.16, 0.5, 0.84)
SCI = ("lnZ", "c_o", "lnKzz", "s_o")
d = np.load("scratch/cold_rows/cold_rows.npz")
post = np.load("scratch/w39_run_check/run_files/nautilus_posterior.npz")
names = [str(n) for n in d["param_names"]]
sci = [names.index(n) for n in SCI]
lw = post["log_w"]; w = np.exp(lw - lw.max()); w /= w.sum()
th_all = post["theta"]
mu = w @ th_all
sd = np.sqrt(w @ (th_all - mu) ** 2)
m = d["block"] == 0
pool = np.where(np.isfinite(d["log_l_cold"][m]), d["log_l_cold"][m] - d["log_l_run"][m], np.nan)
print(f"dL pool: {len(pool)} rows, {np.isnan(pool).mean():.1%} lost; certified: median |dL| {np.nanmedian(np.abs(pool)):.3f}, max {np.nanmax(pool):+.2f}, min {np.nanmin(pool):+.2f}")


def wquant(x, wt):
    o = np.argsort(x); c = np.cumsum(wt[o]); c = (c - 0.5 * wt[o]) / c[-1]
    return np.interp(Q, c, x[o])


def stats(t, dl):
    ok = np.isfinite(dl)
    t, dl = t[ok], dl[ok]
    rew = np.exp(dl - dl.max())
    one = np.ones(len(t))
    quant = max(np.abs((wquant(t[:, j], rew) - wquant(t[:, j], one)) / sd[j]).max() for j in range(t.shape[1]))
    mean = np.abs((rew @ t / rew.sum() - t.mean(axis=0)) / sd)
    ess = rew.sum() ** 2 / (rew**2).sum()
    return quant, mean[sci].max(), mean.max(), ess / len(t)


rng = np.random.default_rng(5)
js = names.index("s_o")
for tilt in (0.0, 0.1, 0.2, 0.3):
    out = []
    for _ in range(3000):
        idx = rng.choice(len(w), size=1484, p=w)
        uq, inv = np.unique(idx, return_inverse=True)
        dl = pool[rng.integers(0, len(pool), len(uq))][inv] + tilt * (th_all[idx, js] - mu[js]) / sd[js]
        out.append(stats(th_all[idx], dl))
    q, m4, mall, ess = np.array(out).T
    print(f"tilt {tilt:.1f} sigma in s_o: quantile median {np.median(q):.3f}, P(>0.1) {np.mean(q > 0.1):.3f} | "
          f"mean of 4: median {np.median(m4):.3f}, 99% {np.percentile(m4, 99):.3f}, P(>0.1) {np.mean(m4 > 0.1):.3f}, "
          f"P(>0.125) {np.mean(m4 > 0.125):.3f} | mean of all 13: median {np.median(mall):.3f}, P(>0.1) {np.mean(mall > 0.1):.3f}, "
          f"P(>0.125) {np.mean(mall > 0.125):.3f} | ESS share {np.median(ess):.2f}")
