"""Does an unfinished fit pass the reweighting rule for the MIRI shared errors? miri_shared_early.py CASE

Run from vulcan-retrieval. Reads, in /scratch/imalsky/unknowns: ckpt/CASE.h5 (the checkpoint), now/CASE_rows.npz (rows
drawn from it by pick_rows.py), their parameters now/CASE_theta.npz and spectra now/CASE_mu_*of3.npz
(miri_shared_spectra.py). A shell the sampler has explored but not filled yet has no volume in the checkpoint: it is
taken from the exploration, bound volume x points kept / points drawn, which the filled shells confirm.
The rule: 500 effective rows, 20 % of the rows before, Pareto k 0.7, no shift above 1 sigma.
The last lines give MIRI's offset, and what limits of +-1200 instead of +-600 ppm on the offsets would change.
"""

import dataclasses, glob, sys
from pathlib import Path

import h5py, jax, numpy as np
from scipy.special import logsumexp
from scipy.stats import genpareto

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from retrieval_framework.nautilus_report import config_from_json
from retrieval_framework.nuisance import make_nuisance_marginal

VISIT = dict(wasp107b="WASP-107b", wasp39b="WASP-39b", hatp12b="HAT-P-12b")
U = "/scratch/imalsky/unknowns/"
c = sys.argv[1]
run = Path(f"{U}now/{c}_all_nautilus")
cfg = config_from_json(run / "config.json")


def bound_volume(b):
    """Natural log of a nautilus bound's volume, from its saved acceptance counts."""
    o, a = b["outer_bound"].attrs, b.attrs
    return logsumexp(o["log_v_all"]) + np.log((1 - o["n_reject"] / o["n_sample"]) * (1 - a["n_reject"] / a["n_sample"]))


with h5py.File(f"{U}ckpt/{c}.h5") as f:
    at = dict(f["sampler"].attrs)
    n, end, drawn = (np.asarray(at[k], float) for k in ("shell_n", "shell_end_exp", "shell_n_sample_exp"))
    explored = np.array([bound_volume(f[f"bound_{i}"]) if i else 0.0 for i in range(len(n))]) + np.log(end / drawn)
full = n > 0
saved = np.where(full, at["shell_log_v"], np.nan)
gap = (explored - saved)[full]
print(f"{c}: {full.sum()} of {len(n)} shells filled")
print(f"explored minus saved ln volume of those {gap.mean():.3f} +- {gap.std():.3f}")
volume = np.where(full, saved, explored)

r, t = np.load(f"{U}now/{c}_rows.npz"), np.load(f"{U}now/{c}_theta.npz")
o = np.load(run / "observations.npz")
mu = np.full((len(r["iw"]), len(o["wl"])), np.nan)
for f in glob.glob(f"{U}now/{c}_mu_*of3.npz"):
    z = np.load(f)
    mu[z["k"]] = z["mu"]
iw = r["iw"].astype(float)
if not full.all():
    # The rows were drawn with an even step in ln volume for the unfilled shells: put the volumes above in.
    s = np.load(run / "shells.npz")
    i0 = np.flatnonzero(s["shell_n"] == 0)[0]
    even = np.where(s["shell_n"] > 0, s["shell_log_v"], 0.0)
    step = np.median(np.diff(even[i0 - 11 : i0 - 1]))
    even[i0:] = even[i0 - 2] + step * np.arange(2, len(even) - i0 + 2)
    iw *= np.exp((volume - even)[np.repeat(np.arange(len(s["cnt"])), s["cnt"])[r["row"]]])
iw /= iw.sum()

group = o["group"].astype(str)
order = [cfg.offset_reference] + [k for k in dict.fromkeys(group) if k != cfg.offset_reference]
q = np.load(U + "rew/shared.npy", allow_pickle=True).item()[VISIT[c]]
m = np.flatnonzero(group == "MIRI")
ix = [int(np.argmin(np.abs(q["lo"] - a))) for a in o["wl_lo"][m]]
two = np.zeros((2, len(group)))
two[:, m] = q["s"][ix], q["r"][ix]
C0 = np.outer(o["sigma"], o["sigma"]) * o["correlation"]


def log_like(cov, cfg=cfg):
    """Log-likelihood of every row under a covariance, offsets and inflation integrated out as in the fit."""
    e = np.sqrt(np.diag(cov))
    N = make_nuisance_marginal(cfg, order, group, cov / np.outer(e, e))
    one = lambda x: N.log_marginal(N.stats(x, jnp.asarray(o["depth"]), jnp.asarray(e)), jnp.asarray(e))
    return np.asarray(jax.jit(jax.vmap(one))(jnp.asarray(mu)))


L0 = log_like(C0)
print(f"rows {len(iw)}, recomputed minus saved log-likelihood at most {np.abs(L0 - r['log_l']).max():.1e}")
size = lambda w: 1 / ((w / w.sum()) ** 2).sum()
rng = np.random.default_rng(1)
wide = dataclasses.replace(cfg, prior_offset_ppm=(-1200.0, 1200.0))
one_each = np.stack([(group == k).astype(float) for k in order[1:]], 1)
i = order[1:].index("MIRI")


def wider_limits(cov, w, like):
    """Print MIRI's offset under a covariance, and the shifts when the offsets' limits are doubled."""
    q = w * np.exp((x := log_like(cov, wide) - like) - x.max())
    q /= q.sum()
    P = np.linalg.solve(cov, one_each)
    off = 1e6 * np.linalg.solve(one_each.T @ P, P.T @ (o["depth"] - mu).T)[i]
    sd = np.sqrt(w @ (off - w @ off) ** 2 + 1e12 * np.linalg.inv(one_each.T @ P)[i, i])
    a = w @ t["theta"]
    most = np.abs((q @ t["theta"] - a) / np.sqrt(w @ (t["theta"] - a) ** 2)).max()
    print(f"  MIRI offset {w @ off:.0f} +- {sd:.0f} ppm; limits of 1200 ppm move no parameter over {most:.2f} widths")


wider_limits(C0, iw, L0)
for tag, scale in (("both shared errors", 1.0), ("half their size", 0.5)):
    cov = C0 + scale**2 * two.T @ two
    D = log_like(cov) - L0
    w = iw * np.exp(D - D.max())
    w /= w.sum()
    pick = rng.integers(0, len(w), (400, len(w)))
    lo, hi = np.percentile([size(w[j]) / size(iw[j]) for j in pick], [2.5, 97.5])
    d = np.sort(rng.choice(D, 4000, p=iw))[::-1]
    k = genpareto.fit(np.exp(d[:190] - d[0]) - np.exp(d[190] - d[0]), floc=0)[0]
    a = iw @ t["theta"]
    shift = (w @ t["theta"] - a) / np.sqrt(iw @ (t["theta"] - a) ** 2)
    print(f"{tag}: effective rows {size(iw):.0f} to {size(w):.0f}", end=", ")
    print(f"{100 * size(w) / size(iw):.0f} % ({100 * lo:.0f}-{100 * hi:.0f}), Pareto k {k:.2f}")
    print("  shifts in widths", {str(x): round(float(v), 2) for x, v in zip(t["names"], shift)})
    wider_limits(cov, w, L0 + D)
