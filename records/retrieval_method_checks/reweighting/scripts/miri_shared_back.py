"""Weight a new fit (with the shared MIRI errors) back to the old errors and compare it with the old fit.

Use, from vulcan-retrieval: miri_shared_back.py CASE DIR.
DIR holds rows.npz (picked rows of the new fit with their chemistry) and mu_*.npz (their binned depths from
miri_shared_spectra.py). If the errors alone moved the fit, the weighted rows give the old fit's means and evidence.
"""

import sys
from pathlib import Path

import jax
import numpy as np

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from retrieval_framework.nautilus_report import config_from_json, weights
from retrieval_framework.nuisance import make_nuisance_marginal

SURVEY = Path(__file__).resolve().parents[5] / "vulcan-retrieval" / "output" / "survey"
case, folder = sys.argv[1], Path(sys.argv[2])
new, old = SURVEY / f"{case}_all_nautilus", SURVEY.with_name("survey_checks") / f"{case}_all_nautilus_before_miri"
cfg = config_from_json(new / "config.json")
obs_new, obs_old = np.load(new / "observations.npz"), np.load(old / "observations.npz")
groups = obs_new["group"].astype(str)
order = [cfg.offset_reference] + [g for g in dict.fromkeys(groups) if g != cfg.offset_reference]

rows = np.load(folder / "rows.npz")
depth = np.full((len(rows["iw"]), len(groups)), np.nan)
for path in folder.glob("mu_*.npz"):
    part = np.load(path)
    depth[part["k"]] = part["mu"]
done = np.isfinite(depth).all(axis=1)
depth, theta, w_new = depth[done], rows["theta"][done], rows["iw"][done] / rows["iw"][done].sum()


def log_like(obs):
    """Offset-marginalized log-likelihood of every row under one data set's errors."""
    marginal = make_nuisance_marginal(cfg, order, groups, obs["correlation"])
    data, sigma = jnp.asarray(obs["depth"]), jnp.asarray(obs["sigma"])
    return np.asarray(jax.jit(jax.vmap(lambda m: marginal.log_marginal(marginal.stats(m, data, sigma), sigma)))(depth))


def fit(folder_):
    """Means and widths of a fit's own posterior, and its log evidence."""
    d = np.load(folder_ / "nautilus_posterior.npz")
    w = weights(d["log_w"])
    mean = w @ d["theta"]
    return mean, np.sqrt(w @ (d["theta"] - mean) ** 2), float(d["logZ_box"])


like_new = log_like(obs_new)
change = log_like(obs_old) - like_new
w_back = w_new * np.exp(change - change.max())
w_back /= w_back.sum()
mean_back = w_back @ theta
width_back = np.sqrt(w_back @ (theta - mean_back) ** 2)
rng = np.random.default_rng(0)
boot = []
for _ in range(300):
    j = rng.integers(0, len(w_back), len(w_back))
    boot.append(w_back[j] @ theta[j] / w_back[j].sum())
error = np.std(boot, axis=0)
(mean_old, width_old, z_old), (mean_new, _, z_new) = fit(old), fit(new)

print(
    f"{case}: {done.sum()} rows, {1 / (w_new**2).sum():.0f} effective; recomputed minus saved log L at most "
    f"{np.abs(like_new - rows['log_l'][done]).max():.1e}"
)
print(f"weighted back: {1 / (w_back**2).sum():.0f} effective, largest weight {w_back.max():.3f}")
z_change = np.log(w_new @ np.exp(change))
print(f"log evidence, old minus new: {z_change:+.2f} from the weights, {z_old - z_new:+.2f} from the two fits")
print("means minus the old fit's, in old widths")
print(f"{'parameter':17s} {'new fit':>8s} {'weighted back':>18s} {'width':>6s}")
shift_new, shift_back = (mean_new - mean_old) / width_old, (mean_back - mean_old) / width_old
for i, name in enumerate(rows["names"]):
    print(
        f"{name:17s} {shift_new[i]:+8.2f} {shift_back[i]:+10.2f} +- {error[i] / width_old[i]:.2f} "
        f"{width_back[i] / width_old[i]:6.2f}"
    )
