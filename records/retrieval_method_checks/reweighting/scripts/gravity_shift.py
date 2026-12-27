"""How far a survey fit moves if its mass prior is centred on the gravity that the transit and the star's velocity give.

Use, from vulcan-retrieval: gravity_shift.py RATIOS.csv [CASE SAME_DIR MOVED_DIR]
RATIOS.csv holds case, g_run, g_transit (cm/s2) and prior_sigma (of ln M).
Linear, every case: a prior centre moved by d moves a Gaussian posterior's mean of x by Cov(x, ln M) / sigma^2 * d.
Direct, one case: SAME_DIR holds rows.npz (picked rows with their chemistry) and mu_*.npz (their binned depths), and
MOVED_DIR the depths of the same rows with ln M moved by d. Each row moves with the prior, so its weight changes by its
likelihood ratio; ln R0 moves too, so that the first detector keeps its mean depth. The chemistry is not solved again.
"""

import csv
import sys
from pathlib import Path

import jax
import numpy as np

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from retrieval_framework.nautilus_report import config_from_json, weights
from retrieval_framework.nuisance import make_nuisance_marginal

SURVEY = Path(__file__).resolve().parents[5] / "vulcan-retrieval" / "output" / "survey"
SHOWN = ("lnZ", "c_o", "s_o", "lnKzz", "Tirr")
N_BOOT = 300


def linear(case, move, sigma):
    """Print the linear shift of the shown parameters, in posterior widths, and its sampling error."""
    fit = np.load(SURVEY / f"{case}_all_nautilus" / "nautilus_posterior.npz")
    names, w, theta = list(fit["param_names"]), weights(fit["log_w"]), fit["theta"]
    centred = theta - w @ theta
    mass = centred[:, names.index("lnM")]
    shift = (w * mass) @ centred / sigma**2 * move / np.sqrt(w @ centred**2)
    print(
        f"{case:11s} {move:+.3f} {sigma:.3f} | "
        + "  ".join(f"{name} {shift[names.index(name)]:+.2f}" for name in SHOWN)
        + f"  +- {np.sqrt(w @ w) * abs(move) / sigma:.2f}"
    )


def depths(folder, shape):
    """Return the binned depths of the picked rows, nan where a row was not computed."""
    out = np.full(shape, np.nan)
    for path in folder.glob("mu_*.npz"):
        part = np.load(path)
        out[part["k"]] = part["mu"]
    return out


def direct(case, same, moved):
    """Print the shift of every parameter from the recomputed spectra."""
    run = SURVEY / f"{case}_all_nautilus"
    cfg, obs, rows = (
        config_from_json(run / "config.json"),
        np.load(run / "observations.npz"),
        np.load(same / "rows.npz"),
    )
    groups, sigma = obs["group"].astype(str), obs["sigma"]
    order = [cfg.offset_reference] + [g for g in dict.fromkeys(groups) if g != cfg.offset_reference]
    shape = (len(rows["iw"]), len(groups))
    before, after = depths(same, shape), depths(moved, shape)
    done = np.isfinite(before + after).all(axis=1)
    before, after, theta, names = before[done], after[done], rows["theta"][done], list(rows["names"])
    w0 = rows["iw"][done] / rows["iw"][done].sum()

    first = groups == cfg.offset_reference
    level = (before[:, first] @ sigma[first] ** -2) / (after[:, first] @ sigma[first] ** -2)
    after, new = after * level[:, None], theta.copy()
    new[:, names.index("lnR0")] += 0.5 * np.log(level)  # depth goes as the radius squared

    marginal = make_nuisance_marginal(cfg, order, groups, obs["correlation"])
    data, err = jnp.asarray(obs["depth"]), jnp.asarray(sigma)
    like = np.asarray(jax.jit(jax.vmap(lambda m: marginal.log_marginal(marginal.stats(m, data, err), err)))(after))
    change = like - rows["log_l"][done]
    w1 = w0 * np.exp(change - change.max())
    w1 /= w1.sum()

    mean0 = w0 @ theta
    width = np.sqrt(w0 @ (theta - mean0) ** 2)
    rng = np.random.default_rng(0)
    boot = []
    for _ in range(N_BOOT):
        j = rng.integers(0, len(w0), len(w0))
        boot.append(w1[j] @ new[j] / w1[j].sum() - w0[j] @ theta[j] / w0[j].sum())
    print(f"{case}, direct: {done.sum()} rows, {1 / (w0 @ w0):.0f} effective before and {1 / (w1 @ w1):.0f} after")
    print(f"log evidence change {np.log(w0 @ np.exp(change)):+.2f}")
    for name, shift, error in zip(names, (w1 @ new - mean0) / width, np.std(boot, axis=0) / width, strict=True):
        if name != "lnM":
            print(f"  {name:17s} {shift:+.2f} +- {error:.2f}")


with open(sys.argv[1]) as table:
    ratios = {
        r["case"]: (np.log(float(r["g_transit"]) / float(r["g_run"])), float(r["prior_sigma"]))
        for r in csv.DictReader(table)
    }
print("case, ln(g transit / g run), prior sigma | shift in posterior widths")
for name_, (move_, sigma_) in ratios.items():
    linear(name_, move_, sigma_)
if len(sys.argv) > 2:
    direct(sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]))
