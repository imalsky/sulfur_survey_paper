"""As spot_sim.py case B/D, with the check's own row draw: 1484 rows by weight, with replacement, from the run's
posterior, so a row drawn twice carries one dL. Also the lost share predicted for a 100 K Tint floor.

Usage (from the vulcan-retrieval root): python -I scratch/pre_final_review/spot_sim_dups.py
"""

import numpy as np

Q = (0.16, 0.5, 0.84)
d = np.load("scratch/cold_rows/cold_rows.npz")
post = np.load("scratch/w39_run_check/run_files/nautilus_posterior.npz")
names = [str(n) for n in d["param_names"]]
lw = post["log_w"]
w = np.exp(lw - lw.max())
w /= w.sum()
th_all = post["theta"]
sd = np.sqrt(w @ (th_all - w @ th_all) ** 2)
m = d["block"] == 0
lr, lc = d["log_l_run"][m], d["log_l_cold"][m]
dl0 = np.where(np.isfinite(lc), lc - lr, np.nan)
cert = dl0[np.isfinite(dl0)]


def wquant(x, wt):
    """Return the weighted 16th, 50th and 84th percentiles of x."""
    o = np.argsort(x)
    c = np.cumsum(wt[o])
    c = (c - 0.5 * wt[o]) / c[-1]
    return np.interp(Q, c, x[o])


def worst(t, dl):
    """Return the largest percentile shift, in posterior sigmas, of any parameter when rows are reweighted by dl."""
    ok = np.isfinite(dl)
    rew = np.exp(dl[ok] - dl[ok].max())
    one = np.ones(ok.sum())
    s = np.array([(wquant(t[ok][:, j], rew) - wquant(t[ok][:, j], one)) / sd[j] for j in range(t.shape[1])])
    return np.abs(s).max()


rng = np.random.default_rng(2)
idx0 = rng.choice(len(w), size=1484, p=w)
print(
    "one draw of 1484 rows by weight: unique rows",
    len(np.unique(idx0)),
    "| largest multiplicity",
    np.bincount(idx0).max(),
)
for label, pool in (("empirical dL incl. lost (24% lost)", dl0), ("certified dL only (no lost rows)", cert)):
    out = []
    for _ in range(2000):
        idx = rng.choice(len(w), size=1484, p=w)
        uq, inv = np.unique(idx, return_inverse=True)
        dl = pool[rng.integers(0, len(pool), len(uq))][inv]  # one dL per distinct row
        out.append(worst(th_all[idx], dl))
    out = np.array(out)
    print(
        f"null with duplicates, {label}: worst-of-39 shift median {np.median(out):.3f} "
        f"(16-84%: {np.percentile(out, 16):.3f}-{np.percentile(out, 84):.3f}); P(<=0.1) {np.mean(out <= 0.1):.3f}"
    )
# rate of the rows that drive it
print(
    "rows with L_cold - L_run > +1:",
    int(np.sum(cert > 1)),
    "of",
    len(cert),
    "| > +0.5:",
    int(np.sum(cert > 0.5)),
    "| < -1:",
    int(np.sum(cert < -1)),
)
for rate_rows in (0, 1, 3):
    pool = cert.copy()
    pool[pool > 1] = 0.0
    pool = np.concatenate([pool, np.full(rate_rows, 2.63)])
    out = []
    for _ in range(1000):
        idx = rng.choice(len(w), size=1484, p=w)
        uq, inv = np.unique(idx, return_inverse=True)
        out.append(worst(th_all[idx], pool[rng.integers(0, len(pool), len(uq))][inv]))
    out = np.array(out)
    print(
        f"  tail rate {rate_rows}/{len(pool)} rows at +2.63: "
        f"median {np.median(out):.3f}, P(<=0.1) {np.mean(out <= 0.1):.3f}"
    )

# lost share under a 100 K floor: a posterior flat in Tint over 100-250 K (the fit is flat there; the prior is uniform)
tint = d["theta"][m][:, names.index("Tint")]
lost0 = np.logical_not(np.isfinite(lc))
lo = tint < 250
f_run = lost0[lo].mean()
f_low = np.mean([np.mean(np.logical_not(np.isfinite(d["log_l_cold"][d["block"] == k]))) for k in (1, 2, 3, 4)])
print(
    f"lost share: rows at the run's Tint < 250 K {lost0[lo].sum()}/{lo.sum()} = {f_run:.3f}; "
    f"Tint moved to 175-100 K mean {f_low:.3f}"
)
for top in (230, 250, 260):
    share_hi = (top - 200) / (top - 100)
    print(
        f"  posterior flat over 100-{top} K: "
        f"predicted lost share {share_hi * f_run + (1 - share_hi) * f_low:.3f} (limit 0.15)"
    )
