"""On the 71 fitted bins: the correlated likelihood against scipy's dense normal, and the diagonal one against the
unmodified code (loaded from orig/ under another name).
"""
import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from scipy.stats import multivariate_normal

SN = Path(__file__).resolve().parent
os.chdir(SN / "repo")
import jax

jax.config.update("jax_enable_x64", True)
from retrieval_framework import nuisance, observations as OBS
from retrieval_framework.run_setup import load_spec

assert str(SN) in nuisance.__file__, nuisance.__file__
sp = importlib.util.spec_from_file_location("nuisance_orig", SN / "orig/src/retrieval_framework/nuisance.py")
orig = importlib.util.module_from_spec(sp)
sys.modules["nuisance_orig"] = orig
sp.loader.exec_module(orig)

out = {}
for name in ("hd189733b_all_shared_noise", "hd189733b_all"):
    out[name] = load_spec(SN / f"repo/runs/survey/{name}.yaml").cfg
cfg = out["hd189733b_all_shared_noise"]
obs, obs0 = OBS.load_real_observations(cfg), OBS.load_real_observations(out["hd189733b_all"])
print({k: getattr(v, "shape", v if k == "groups" else type(v)) for k, v in obs.items()})
dk = [k for k in obs if isinstance(obs[k], np.ndarray) and k in obs0 and obs[k].dtype.kind == "f" and not np.array_equal(obs[k], obs0[k])]
print("arrays that differ from the survey's:", dk, "| depth shift, max ppm", 1e6 * np.abs(obs["depth"] - obs0["depth"]).max())
grp, rho, d, s = np.asarray(obs["group"]), obs["correlation"], obs["depth"], obs["sigma"]
groups = list(obs["groups"])
s0 = obs0["sigma"]
for g in groups:
    print(g, (grp == g).sum(), "median error ppm: matrix", np.median(s[grp == g]) * 1e6, "survey", np.median(s0[grp == g]) * 1e6)
rng = np.random.default_rng(0)
lo, hi = (v * 1e-6 for v in cfg.prior_offset_ppm)
x, wx = np.polynomial.legendre.leggauss(300)
new, old, dia = (nuisance.make_nuisance_marginal(cfg, groups, grp, rho), orig.make_nuisance_marginal(cfg, groups, grp),
                 nuisance.make_nuisance_marginal(cfg, groups, grp))
eye = nuisance.make_nuisance_marginal(cfg, groups, grp, np.eye(len(d)))
worst = dict(dense=0.0, diagonal=0.0, identity=0.0)
for trial in range(200):
    wl = (np.arange(len(d)) - len(d) / 2) / len(d)
    mu = d + rng.normal(0, 60e-6) * wl + rng.normal(0, 150e-6) * (grp != groups[0]) + s * rng.standard_normal(len(d))
    want = 0.0
    for k, g in enumerate(groups):
        i = grp == g
        cov = rho[np.ix_(i, i)] * np.outer(s[i], s[i])
        dist = multivariate_normal(mu[i], cov)
        if k == 0:
            want += dist.logpdf(d[i])
            continue
        u = np.linalg.solve(cov, np.ones(i.sum()))
        mid, sd = u @ (d - mu)[i] / u.sum(), 1 / np.sqrt(u.sum())
        a, c = max(lo, mid - 12 * sd), min(hi, mid + 12 * sd)
        o = 0.5 * (c + a) + 0.5 * (c - a) * x
        want += logsumexp(dist.logpdf(d[i] - o[:, None]), b=0.5 * (c - a) * wx) - np.log(hi - lo)
    L = lambda m, e: float(m.log_marginal(m.stats(mu, d, e), e))
    worst["dense"] = max(worst["dense"], abs(L(new, s) - want))
    worst["diagonal"] = max(worst["diagonal"], abs(L(dia, s0) - L(old, s0)))
    worst["identity"] = max(worst["identity"], abs(L(eye, s0) - L(old, s0)))
print("200 random spectra, largest |difference in ln L|:", worst, "| typical ln L", want)
