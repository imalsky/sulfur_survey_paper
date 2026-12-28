"""Weight finished fits to wider limits on the detector offsets and print how far each posterior moves.

Use, from vulcan-retrieval: offset_limits.py LIMIT_PPM CASE...
A run logs, for every row it evaluated, the statistics that the integral over the offsets needs, so no spectrum is
computed. Shifts are in the fit's own posterior widths. A row whose best offset lies far outside the fit's limits was
rarely sampled, so a shift is a lower bound when much of the weighted posterior lies there.
"""

import dataclasses
import sys
from pathlib import Path

import jax
import numpy as np

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from retrieval_framework.nautilus_report import config_from_json, weights
from retrieval_framework.nuisance import make_nuisance_marginal

SURVEY = Path(__file__).resolve().parents[5] / "vulcan-retrieval" / "output" / "survey"
MATCH_TOL = 1e-9  # a posterior row and its logged row are the same point of the unit cube


def logged_stats(folder, post, rows):
    """Offset statistics of posterior rows, matched to the run's log by log-likelihood and position."""
    parts = [np.load(f) for f in sorted((folder / "nuisance").glob("nuisance_*.npz"))]
    z, like, stats = (np.concatenate([p[k] for p in parts]) for k in ("z", "log_l", "stats"))
    order = np.argsort(like, kind="stable")
    first = np.searchsorted(like[order], post["log_l"][rows])
    found = order[np.minimum(first, len(order) - 1)]
    unit = 1 / (1 + np.exp(-post["u"][rows]))
    far = np.abs(z[found] - unit).max(axis=1) > MATCH_TOL
    if far.any() or not np.array_equal(like[found], post["log_l"][rows]):
        raise ValueError(f"{folder}: {far.sum()} of {len(rows)} posterior rows are not in the log")
    return stats[found]


def quantiles(x, w):
    """Weighted 0.15, 16, 50, 84 and 99.85 % points of x."""
    j = np.argsort(x)
    return np.round(np.interp([0.0015, 0.16, 0.5, 0.84, 0.9985], np.cumsum(w[j]), x[j])).astype(int)


def check(case, limit):
    """Print one fit's offsets and parameter shifts under offsets uniform within +-limit ppm."""
    folder = SURVEY / f"{case}_all_nautilus"
    cfg, obs = config_from_json(folder / "config.json"), np.load(folder / "observations.npz")
    post = dict(np.load(folder / "nautilus_posterior.npz"))
    groups = obs["group"].astype(str)
    order = [cfg.offset_reference] + [g for g in dict.fromkeys(groups) if g != cfg.offset_reference]
    w = weights(post["log_w"])
    rows = np.flatnonzero(w > 0)
    w, theta, stats, sigma = w[rows], post["theta"][rows], logged_stats(folder, post, rows), obs["sigma"]
    like = {}
    offsets = {}
    for ppm in (cfg.prior_offset_ppm[1], limit):
        wide = dataclasses.replace(cfg, prior_offset_ppm=(-ppm, ppm))
        marginal = make_nuisance_marginal(wide, order, groups, obs["correlation"])
        by_row = jax.jit(jax.vmap(lambda s, m=marginal: m.log_marginal(s, jnp.asarray(sigma))))
        like[ppm] = np.asarray(by_row(jnp.asarray(stats)))
        offsets[ppm] = np.asarray(marginal.draw(stats, sigma, np.random.default_rng(1)))
    fit = cfg.prior_offset_ppm[1]
    change = like[limit] - like[fit]
    wider = w * np.exp(change - change.max())
    wider /= wider.sum()
    mean = w @ theta
    width = np.sqrt(w @ (theta - mean) ** 2)
    shift = (wider @ theta - mean) / width
    print(
        f"{case}: effective rows {1 / (w @ w):.0f}, {1 / (wider @ wider):.0f} after; recomputed minus saved log L at "
        f"most {np.abs(like[fit] - post['log_l'][rows]).max():.0e}; largest shift {np.abs(shift).max():.2f}"
    )
    for k, name in enumerate(marginal.names):
        print(f"  {name:14s} {quantiles(offsets[fit][:, k], w)} to {quantiles(offsets[limit][:, k], wider)}")
    print("  " + "; ".join(f"{n} {s:+.2f}" for n, s in zip(post["param_names"], shift, strict=True)))


if __name__ == "__main__":
    print(f"offset limits +-600 to +-{sys.argv[1]} ppm; offsets at 0.15, 16, 50, 84 and 99.85 %, ppm")
    for name in sys.argv[2:]:
        check(name, float(sys.argv[1]))
