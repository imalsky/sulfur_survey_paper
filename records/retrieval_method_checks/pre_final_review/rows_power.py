"""False alarms and power of the mean-shift cold check against the number of posterior rows solved cold.

Same model as the tracked mean_shift_sim.py (dL drawn from the 152 certified rows, 8 % of distinct rows lost).
Usage (from the vulcan-retrieval root): python -I <this file>
"""

import numpy as np

SCI = ("lnZ", "c_o", "lnKzz", "s_o")
LOST, TRIALS = 0.08, 2000
d = np.load("scratch/cold_rows/cold_rows.npz")
post = np.load("scratch/w39_run_check/run_files/nautilus_posterior.npz")
names = [str(n) for n in d["param_names"]]
sci = [names.index(n) for n in SCI]
js = names.index("s_o")
lw = post["log_w"]
w = np.exp(lw - lw.max())
w /= w.sum()
th_all = post["theta"][:, sci]
mu = w @ th_all
sd = np.sqrt(w @ (th_all - mu) ** 2)
k = SCI.index("s_o")
m = (d["block"] == 0) & np.isfinite(d["log_l_cold"])
pool = d["log_l_cold"][m] - d["log_l_run"][m]
rng = np.random.default_rng(7)
for n_rows in (1484, 2968, 4452, 5936):
    res = {}
    for tilt in (0.0, -0.1, 0.1):
        out = np.empty(TRIALS)
        for t in range(TRIALS):
            idx = rng.choice(len(w), size=n_rows, p=w)
            uq, inv = np.unique(idx, return_inverse=True)
            dl_u = pool[rng.integers(0, len(pool), len(uq))]
            dl_u[rng.random(len(uq)) < LOST] = np.nan
            dl = dl_u[inv] + tilt * (th_all[idx, k] - mu[k]) / sd[k]
            ok = np.isfinite(dl)
            th, rew = th_all[idx][ok], np.exp(dl[ok] - np.nanmax(dl))
            out[t] = np.abs((rew @ th / rew.sum() - th.mean(axis=0)) / sd).max()
        res[tilt] = out
    lim1 = np.percentile(res[0.0], 99)
    line = "  ".join(
        f"limit {lim:.3f}: false {np.mean(res[0.0] > lim):.3f}, "
        f"found -0.1/+0.1 {np.mean(res[-0.1] > lim):.2f}/{np.mean(res[0.1] > lim):.2f}"
        for lim in (0.125, 0.1, lim1)
    )
    print(f"rows {n_rows} ({len(np.unique(rng.choice(len(w), size=n_rows, p=w)))} distinct): {line}", flush=True)
