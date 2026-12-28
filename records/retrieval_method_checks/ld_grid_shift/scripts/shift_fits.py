"""Shift of a finished fit when its data are replaced by the depths another limb-darkening choice gives.

Use, from vulcan-retrieval: shift_fits.py DRAWS_DIR DEPTHS_DIR OUT.csv [CASE ...]
DRAWS_DIR holds <case>/rows.npz (picked rows, pick_rows.py) and <case>/mu.npz (draw_spectra.py); DEPTHS_DIR holds
<Planet>.csv (grid_depths.py). Errors, correlations, offsets and priors stay those of the fit.
An even change of depth moves the radius and little else, so every row's ln R0 is first moved by one common amount, the
one that best takes up the change (`radius`), and the rows are then weighted by exp(ln L new - ln L old). A move by a
constant keeps the weights exact while the ln R0 prior stays flat; rows that leave its range get no weight.
Shifts are weighted means after minus before, in the fit's own posterior widths, with bootstrap errors.
A change too large for the rows (`pass` false) is also made in part (`share`), and the shift divided by that share.
OUT_quoted.csv holds one line a fit and choice: the largest share that passes, and the factor on each amount.
"""

import itertools
import sys
from pathlib import Path

import jax
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from retrieval_framework.nautilus_report import config_from_json, weights
from retrieval_framework.nuisance import make_nuisance_marginal

SURVEY = Path("output/survey")
PLANET = {"gj3470b": "GJ3470b", "hatp12b": "HAT-P-12b", "hatp1b": "HAT-P-1b", "hatp26b": "HAT-P-26b",
          "hatp30b": "HAT-P-30b", "hd189733b": "HD189733b", "hd209458b": "HD209458b", "ngts2b": "NGTS-2b",
          "toi1130b": "TOI-1130b", "wasp107b": "WASP-107b", "wasp15b": "WASP-15b", "wasp166b": "WASP-166b",
          "wasp39b": "WASP-39b", "wasp80b": "WASP-80b", "wasp96b": "WASP-96b"}  # fmt: skip
SAME_EDGE_UM = 1e-3
SAME_LOG_L = 0.02  # largest difference allowed between a row's recomputed and saved log-likelihood
MAX_RADIUS = 0.02  # in ln R0
RADIUS_WINDOW = 2e-3  # in ln R0, about the first guess
TAIL_SHARE = 0.2  # of the rows, for the Pareto k
BOOTSTRAPS = 300
QUOTED = ("lnZ", "c_o", "s_o", "lnKzz")
CHOICES = ("kurucz", "stagger", "strength")
SHARES = (1.0, 0.5, 0.25, 0.125)  # of the change of depth
MIN_ROWS, MIN_KEPT, MAX_PARETO_K = 500, 0.2, 0.7  # the survey's rule for a reweighted fit
# the fitted detector of each offset group, and the ending of the visit's name where the planet has several modes
DETECTOR = {"NIRISS": ("order1", "order2"), "NRS1": ("nrs1",), "NRS2": ("nrs2",), "G395M": ("nrs1",),
            "F322W2": ("nrcalong",), "F444W": ("nrcalong",), "MIRI": ("mirimage",)}  # fmt: skip
VISIT_ENDING = {"NIRISS": "_SOSS", "F322W2": "_F322W2", "F444W": "_F444W", "MIRI": "_MIRI_LRS"}


def fitted_bins(table, obs):
    """Return the rows of a grid_depths table that belong to the fit's bins, in the fit's order."""
    nirspec = np.logical_not(table.visit.str.contains("SOSS|F322W2|F444W|MIRI"))
    out = []
    for group, lo, hi in zip(obs["group"].astype(str), obs["wl_lo"], obs["wl_hi"], strict=True):
        visit = table.visit.str.endswith(VISIT_ENDING[group]) if group in VISIT_ENDING else nirspec
        near = (np.abs(table.lo_um - lo) < SAME_EDGE_UM) & (np.abs(table.hi_um - hi) < SAME_EDGE_UM)
        found = table.index[visit & near & table.detector.isin(DETECTOR[group])]
        if len(found) != 1:
            raise ValueError(f"{group} bin {lo:.4f}-{hi:.4f} um: {len(found)} rows in the depth table")
        out.append(found[0])
    return table.loc[out].reset_index(drop=True)


def pareto_k(w):
    """Shape of a generalized Pareto law fitted to the largest weights (Zhang & Stephens 2009), as PSIS does."""
    x = np.sort(w)
    m = int(min(TAIL_SHARE * len(x), 3 * np.sqrt(len(x))))
    y = x[-m:] - x[-m - 1]
    y = y[y > 0]
    n = len(y)
    grid = 30 + int(np.sqrt(n))
    b = 1 / y[-1] + (1 - np.sqrt(grid / (np.arange(1, grid + 1) - 0.5))) / 3 / y[int(n / 4 + 0.5) - 1]
    k = np.log1p(-b[:, None] * y).mean(axis=1)
    log_post = n * (np.log(-b / k) - k - 1)
    post = 1 / np.exp(log_post - log_post[:, None]).sum(axis=1)
    return (np.log1p(-(b @ post) * y).mean() * n + 5) / (n + 10)


def radius_slopes(rows, z):
    """Return d(depth)/d(ln R0) of every row, from a regression on the rows where it was computed, and its miss."""
    k, theta, mu = z["radius_row"], rows["theta"], z["mu"]
    centre, scale = theta[k].mean(axis=0), theta[k].std(axis=0)
    design = np.column_stack([np.ones(len(mu)), mu.mean(axis=1), (theta - centre) / scale])
    ratio = z["dmu"] / mu[k]
    odd, even = k[1::2], k[::2]
    test = design[odd] @ np.linalg.lstsq(design[even], ratio[::2], rcond=None)[0]
    slope = design @ np.linalg.lstsq(design[k], ratio, rcond=None)[0] * mu
    return slope, np.std(test - ratio[1::2]) / ratio.mean()


def check(case, draws, depths):  # size-limit-ok: one ordered measurement
    """Weight one fit to every alternative; return its table rows."""
    folder = SURVEY / f"{case}_all_nautilus"
    cfg, obs = config_from_json(folder / "config.json"), np.load(folder / "observations.npz")
    post = np.load(folder / "nautilus_posterior.npz")
    rows, z = dict(np.load(draws / case / "rows.npz")), dict(np.load(draws / case / "mu.npz"))
    bins = fitted_bins(pd.read_csv(depths / f"{PLANET[case]}.csv"), obs)
    groups, sigma = obs["group"].astype(str), jnp.asarray(obs["sigma"])
    order = [cfg.offset_reference] + [g for g in dict.fromkeys(groups) if g != cfg.offset_reference]
    marginal = make_nuisance_marginal(cfg, order, groups, obs["correlation"])

    @jax.jit
    def log_like(mu, data):
        return jax.vmap(lambda m: marginal.log_marginal(marginal.stats(m, data, sigma), sigma))(mu)

    names, theta, mu = list(rows["names"]), rows["theta"], z["mu"]
    good = np.isfinite(mu).all(axis=1)
    old = np.asarray(log_like(jnp.asarray(mu), jnp.asarray(obs["depth"])))
    off = np.abs(old - rows["log_l"])[good]
    w0 = np.where(good, rows["iw"], 0.0)
    w0 /= w0.sum()
    slope, slope_miss = radius_slopes(rows, z)
    ir = names.index("lnR0")
    lo, hi = post["prior_lo"][ir], post["prior_hi"][ir]
    w = weights(post["log_w"])
    keep = w > 0
    mean = w[keep] @ post["theta"][keep]
    width = np.sqrt(w[keep] @ (post["theta"][keep] - mean) ** 2)
    print(
        f"{case}: {good.sum()} rows, {1 / (w0 @ w0):.0f} effective; recomputed minus saved log L: median "
        f"{np.median(off):.1e}, 99 % {np.quantile(off, 0.99):.1e}, largest {off.max():.1e}; radius slope good to "
        f"{100 * slope_miss:.1f} %; picked rows' means within {np.abs((w0 @ theta - mean) / width).max():.2f} widths",
        flush=True,
    )
    if np.quantile(off, 0.99) > SAME_LOG_L:
        raise ValueError(f"{case}: the rows' log-likelihoods are not reproduced")

    def weighted(move, data):
        inside = (theta[:, ir] + move >= lo) & (theta[:, ir] + move <= hi)
        d = np.where(good & inside, np.asarray(log_like(jnp.asarray(mu + move * slope), data)) - old, -np.inf)
        v = w0 * np.exp(d - d.max())
        return v / v.sum(), d

    out, before = [], 1 / (w0 @ w0)
    for name, share in itertools.product([c for c in CHOICES if c in bins], SHARES):
        change = share * bins[name].to_numpy() * 1e-6
        data = jnp.asarray(obs["depth"] + change)

        def spread(move, data=data):
            return float(np.sum(weighted(move, data)[0] ** 2))

        guess = np.average(change / slope[good].mean(axis=0), weights=obs["sigma"] ** -2)
        guess = float(np.clip(guess, -MAX_RADIUS, MAX_RADIUS))
        near = (guess - RADIUS_WINDOW, guess + RADIUS_WINDOW)
        best = minimize_scalar(lambda x: np.log(spread(x)), bounds=near, method="bounded", options={"xatol": 1e-6}).x
        move = min((best, 0.0), key=spread)
        v, d = weighted(move, data)
        moved = theta.copy()
        moved[:, ir] += move
        shift = (v @ moved - w0 @ theta) / width / share
        rng = np.random.default_rng(0)
        boot = []
        for _ in range(BOOTSTRAPS):
            j = rng.integers(0, len(v), len(v))
            boot.append((v[j] @ moved[j] / v[j].sum() - w0[j] @ theta[j] / w0[j].sum()) / width / share)
        err = np.std(boot, axis=0)
        row = {
            "case": case, "choice": name, "share": share,
            "mean_ppm": bins[name].mean(), "scatter_ppm": bins[name].std(),
            "radius": move, "n_eff": 1 / (v @ v), "n_eff_before": before,
            "pareto_k": pareto_k(np.exp(d[good] - d.max())), "ln_z": np.log(w0[good] @ np.exp(d[good])),
        }  # fmt: skip
        row["pass"] = row["n_eff"] >= max(MIN_ROWS, MIN_KEPT * before) and row["pareto_k"] <= MAX_PARETO_K
        row |= dict(zip(names, shift, strict=True)) | {f"{n}_err": e for n, e in zip(names, err, strict=True)}
        row |= {f"{n}_width": x for n, x in zip(names, width, strict=True)}
        out.append(row)
        print(
            f"  {name:8s} x {share:5.3f}: rows {row['n_eff']:5.0f}, k {row['pareto_k']:+.2f}, "
            f"{'pass' if row['pass'] else 'fail'}, ln Z {row['ln_z']:+6.2f}; "
            + ", ".join(f"{n} {row[n]:+.2f}+-{row[f'{n}_err']:.2f}" for n in QUOTED),
            flush=True,
        )
    return out


def write_quoted(table, out_file):
    """Write the shifts to quote: from the largest share that passes, or from the smallest share where none does."""
    rows = []
    for (case, choice), g in table.groupby(["case", "choice"], sort=False):
        row = g[g["pass"]].nlargest(1, "share") if g["pass"].any() else g.nsmallest(1, "share")
        row = row.iloc[0]
        line = {"case": case, "choice": choice, "share": row["share"], "pass": row["pass"], "ln_z_full": g.ln_z.iloc[0]}
        for name in QUOTED:
            line |= {name: row[name], f"{name}_err": row[f"{name}_err"]}
            line[f"{name}_factor"] = np.exp(row[name] * row[f"{name}_width"])
        rows.append(line)
    pd.DataFrame(rows).round(3).to_csv(out_file, index=False)


if __name__ == "__main__":
    draws_dir, depths_dir, out_file = (Path(a) for a in sys.argv[1:4])
    table = [r for c in (sys.argv[4:] or sorted(PLANET)) for r in check(c, draws_dir, depths_dir)]
    pd.DataFrame(table).round(5).to_csv(out_file, index=False)
    write_quoted(pd.DataFrame(table), out_file.with_name(f"{out_file.stem}_quoted.csv"))
