"""Hidden SO2 band on a new giant, from posterior draws of its fit solved again.  python new_giant.py PLANET   (after fresh.sh)

The steps and bands of fixed.py "narrow"; the marks are in new_planets_marks.txt. Every solved draw is used, with prior weight 1 / likelihood.
Saves the score and the fakes' scores (with and without SO2) to new_giants/PLANET.npz for the sum over planets.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

ROOT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
H = ROOT / "scratch/excess"
WINDOWS, OFFSET, N_FAKE = ((3.93, 4.16), (7.0, 8.0)), 600e-6 / np.sqrt(3), 500
rng = np.random.default_rng(3)
p = sys.argv[1]
f, gone = np.load(H / f"fresh/{p}.npz"), np.load(H / f"fresh/gone_{p}.npz")
run = ROOT / f"output/survey/{p}_all_nautilus"
o, ref = np.load(run / "observations.npz"), json.loads((run / "config.json").read_text())["offset_reference"]
g, s, y = o["group"].astype(str), o["sigma"], o["depth"]
c = s[:, None] * (o["correlation"] if "correlation" in o else np.eye(s.size)) * s
for q in dict.fromkeys(g):
    if q != ref:
        c = c + OFFSET**2 * np.outer(g == q, g == q)


def inverse_root(a):
    return np.linalg.inv(np.linalg.cholesky(a))


hide = np.any([(o["wl_lo"] >= a) & (o["wl_hi"] <= b) for a, b in WINDOWS], 0)
keep = np.logical_not(hide)
root, w, v = np.linalg.cholesky(c), inverse_root(c), inverse_root(c[np.ix_(keep, keep)])
mu, m0 = f["mu"][gone["use"]], gone["SO2"]
prior = 0.5 * (((y - mu) @ w.T) ** 2).sum(1)


def ess(a):
    q = np.exp(a - logsumexp(a))
    return 1 / (q**2).sum()


def score(yy):
    """ln p(hidden | rest) with SO2 minus without, ln B on all bins, fewest effective draws of the four sums."""
    a = [prior - 0.5 * (((yy - m) @ w.T) ** 2).sum(1) for m in (mu, m0)]
    b = [prior - 0.5 * (((yy - m)[:, keep] @ v.T) ** 2).sum(1) for m in (mu, m0)]
    za, zb = [logsumexp(k) for k in a], [logsumexp(k) for k in b]
    return za[0] - zb[0] - za[1] + zb[1], za[0] - za[1], min(ess(k) for k in (*a, *b))


got = score(y)
src = rng.choice(len(mu), N_FAKE)
with_gas = np.array([score(mu[i] + root @ rng.normal(size=y.size))[0] for i in src])
without = np.array([score(m0[i] + root @ rng.normal(size=y.size))[0] for i in src])
half = [np.array_split(rng.permutation(len(mu)), 2) for _ in range(50)]
full = prior.copy(), mu.copy(), m0.copy()
spread = []
for a in half:
    prior, mu, m0 = (k[a[0]] for k in full)
    spread.append(score(y)[0])
prior, mu, m0 = full
effect = (mu - m0).mean(0)
print(f"{p}: {len(mu)} draws, {hide.sum()} hidden bins, chi2 of the draws {np.median(2 * prior):.1f} for {y.size} bins, SO2 changes the spectrum by at most {np.abs(effect).max() * 1e6:.0f} ppm")
print(f"  score {got[0]:.2f} (halves of the draws scatter by {np.std(spread):.2f}), ln B on all bins {got[1]:.2f}, fewest effective draws {got[2]:.1f}")
print(f"  expected if the chemistry is right (16, 50, 84 %) {np.percentile(with_gas, [16, 50, 84]).round(2)}, SO2-free fakes as high {(without >= got[0]).mean():.3f}")
(H / "new_giants").mkdir(exist_ok=True)
np.savez(H / f"new_giants/{p}.npz", score=got[0], with_gas=with_gas, without=without)
