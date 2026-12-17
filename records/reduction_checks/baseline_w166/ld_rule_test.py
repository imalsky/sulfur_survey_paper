"""Known-answer test of four limb-darkening rules on WASP-166b G395M light curves, with many noise draws.

usage: ld_rule_test.py LCDATA_H5 PUBLISHED_CSV OUT_CSV NPROC
Four channels across the band. Each synthetic light curve is a batman transit at the published orbit with the
published depth of that bin, plus the real residuals of that channel shifted in time by a random amount, so the
noise keeps its real scatter and correlation. Two truths: the model's quadratic coefficients, and the model's
plus the shift the white light curve prefers (WHITE_SHIFT). Each curve is fitted by four rules:
  fixed   coefficients held at the model, least squares (the survey's rule)
  free    u1 and u2 uniform in 0-1, posterior median (the published rule), and its least-squares solution
  g05     normal priors of width 0.05 around the model, no bounds, posterior median
  g10     the same with width 0.10
The light curves are binned by TIME_BIN integrations to keep the run short. The table has one row a draw; the
summary gives the mean of fitted minus injected for each rule, and how often the 16-84 % interval holds the truth.
"""

import multiprocessing
import pathlib
import sys

import emcee
import numpy as np
import pandas as pd
import xarray as xr
from offset_ladder import EDGE_TOL_UM, PPM, PUBLISHED_ORBIT, fit, transit

SEED = 20261218
CHANNELS = (8, 48, 88, 120)  # of the 128 compared bins: near 3.0, 3.7, 4.5 and 5.0 um
NDRAW = 200
TIME_BIN = 8  # integrations averaged into one point (3.6 s each)
NWALKERS, NBURN, NSTEPS = 24, 500, 1000
WHITE_SHIFT = (
    0.007,
    0.040,
)  # white-light fitted minus model coefficients (offset_ladder.log: 0.078, 0.163 - 0.071, 0.123)
# published normal priors (mean, sigma): rp, c0, c1, trace position, trace width; then the error multiplier
PRIORS = {"rp": (0.053691, 0.01), "c0": (1.0, 0.01), "c1": (0.0, 0.01), "d0": (0.0, 0.1), "d1": (0.0, 10.0)}
MULT_PRIOR = (1.74, 0.75)
WALKER_STEP = np.array([1e-4, 1e-5, 1e-5, 0.01, 0.01, 1e-4, 1e-3, 0.01])  # rp, c0, c1, u1, u2, d0, d1, multiplier
RULES = {"free": None, "g05": 0.05, "g10": 0.10}  # prior width around the model; None is uniform in 0-1
NAMES = ["rp", "c0", "c1", "u1", "u2", "d0", "d1"]


def bin_time(values: np.ndarray, error: bool = False) -> np.ndarray:
    """Average a time series (last axis) in blocks of TIME_BIN points; errors are combined in quadrature."""
    n = values.shape[-1] // TIME_BIN * TIME_BIN
    blocks = values[..., :n].reshape(*values.shape[:-1], -1, TIME_BIN)
    if error:
        return np.sqrt(np.nansum(blocks**2, axis=-1)) / np.sum(np.isfinite(blocks), axis=-1)
    return np.nanmean(blocks, axis=-1)


def posterior(time, flux, err, decor, start, model_ld, width, seed):
    """Sample the published model with one limb-darkening prior; return the 50th, 16th and 84th depth percentiles."""
    good = np.isfinite(flux)
    t, f, e = time[good], flux[good], err[good]
    series = [d[good] for d in decor]
    params, model = transit(t, PUBLISHED_ORBIT)
    centre = t.mean()

    def lnprob(p):
        v = dict(zip(NAMES, p[:-1]))
        mult = p[-1]
        if v["rp"] <= 0.0 or mult <= 0.0:
            return -np.inf
        if width is None:
            if not (0.0 <= v["u1"] <= 1.0 and 0.0 <= v["u2"] <= 1.0):
                return -np.inf
            lnp = 0.0
        else:
            lnp = -0.5 * (((v["u1"] - model_ld[0]) / width) ** 2 + ((v["u2"] - model_ld[1]) / width) ** 2)
        params.rp, params.u = v["rp"], [v["u1"], v["u2"]]
        lc = model.light_curve(params) * (v["c0"] + v["c1"] * (t - centre))
        if not np.all(np.isfinite(lc)):
            return -np.inf
        for j, s in enumerate(series):
            lc = lc * (1.0 + v[f"d{j}"] * s)
        lnp += -0.5 * np.sum(((lc - f) / (mult * e)) ** 2) - f.size * np.log(mult)
        for name, (mean, sigma) in PRIORS.items():
            lnp -= 0.5 * ((v[name] - mean) / sigma) ** 2
        return lnp - 0.5 * ((mult - MULT_PRIOR[0]) / MULT_PRIOR[1]) ** 2

    rng = np.random.default_rng(seed)
    walkers = start + WALKER_STEP * rng.standard_normal((NWALKERS, start.size))
    if width is None:
        walkers[:, 3:5] = np.clip(walkers[:, 3:5], 1e-3, 1.0 - 1e-3)
    sampler = emcee.EnsembleSampler(NWALKERS, start.size, lnprob)
    sampler.random_state = np.random.RandomState(seed % 2**32).get_state()
    sampler.run_mcmc(walkers, NBURN + NSTEPS)
    depth = sampler.get_chain(discard=NBURN, flat=True)[:, 0] ** 2 * PPM
    return tuple(np.percentile(depth, [50, 16, 84]))


def one_draw(args) -> dict:
    """Make one synthetic light curve and fit it by every rule."""
    k, truth, draw, time, resid, err, decor, rp, model_ld = args
    rng = np.random.default_rng([SEED, k, draw, int(truth == "shifted")])
    true_ld = model_ld + (np.array(WHITE_SHIFT) if truth == "shifted" else 0.0)
    params, model = transit(time, PUBLISHED_ORBIT)
    params.rp, params.u = rp, list(true_ld)
    flux = model.light_curve(params) + np.roll(resid, rng.integers(1, resid.size))
    row = {"channel": k, "truth": truth, "draw": draw, "injected": rp**2 * PPM}
    row["fixed"] = fit(time, flux, err, PUBLISHED_ORBIT, model_ld, [])[0].x[0] ** 2 * PPM
    sol, names = fit(time, flux, err, PUBLISHED_ORBIT, None, decor)
    if names != NAMES:
        raise ValueError(f"offset_ladder.fit returned the parameters {names}, not {NAMES}")
    row["free_lsq"] = sol.x[0] ** 2 * PPM
    start = np.append(sol.x, np.sqrt(np.mean(sol.fun**2)))
    for j, (rule, width) in enumerate(RULES.items()):
        seed = int(rng.integers(0, 2**31)) + j
        row[rule], row[rule + "_p16"], row[rule + "_p84"] = posterior(
            time, flux, err, decor, start, model_ld, width, seed
        )
    return row


def main() -> None:
    """Build the jobs, run them and print the summary."""
    lc_file, pub_file, out_file = (pathlib.Path(a) for a in sys.argv[1:4])
    with xr.open_dataset(lc_file, engine="h5netcdf") as ds:
        time = bin_time(ds["time"].to_numpy())
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        err = np.where(np.isfinite(flux), ds["err"].to_numpy(), np.nan)
        model_ld = ds["exotic-ld_quad"].to_numpy()
        decor = [bin_time(ds[k].to_numpy() - np.nanmean(ds[k].to_numpy())) for k in ("centroid_y", "centroid_sy")]
        lo, hi = ds["wave_low"].to_numpy(), ds["wave_hi"].to_numpy()
    scale = np.nanmedian(flux, axis=1, keepdims=True)
    flux, err = bin_time(flux / scale), bin_time(err / scale, error=True)
    pub = pd.read_csv(pub_file)
    jobs = []
    for k in CHANNELS:
        m = np.flatnonzero(
            (np.abs(pub["wave_low"] - lo[k]) < EDGE_TOL_UM) & (np.abs(pub["wave_hig"] - hi[k]) < EDGE_TOL_UM)
        )
        if len(m) != 1:
            raise ValueError(f"{pub_file.name}: bin {lo[k]}-{hi[k]} um matches {len(m)} published bins")
        rp = float(pub["rp/rs"].to_numpy()[m[0]])
        if not np.all(np.isfinite(flux[k])):
            raise ValueError(f"channel {k} has masked points after binning by {TIME_BIN}; pick another channel")
        sol, names = fit(time, flux[k], err[k], PUBLISHED_ORBIT, None, decor)
        resid = sol.fun * err[k]
        for truth in ("model", "shifted"):
            jobs += [(k, truth, d, time, resid, err[k], decor, rp, model_ld[k]) for d in range(NDRAW)]
    with multiprocessing.Pool(int(sys.argv[4])) as pool:
        out = pd.DataFrame(pool.map(one_draw, jobs, chunksize=4))
    out.to_csv(out_file, index=False, float_format="%.3f")

    print(
        f"{NDRAW} draws a cell, light curves binned by {TIME_BIN} ({time.size} points), {NWALKERS} walkers, "
        f"{NSTEPS} steps after {NBURN}"
    )
    print(
        "fitted minus injected, mean +- its error (ppm); in brackets the share of 16-84 % intervals holding the truth"
    )
    print("wave (um)  truth      fixed          free, lsq      free, median          g05, median           g10, median")
    for k in CHANNELS:
        for truth in ("model", "shifted"):
            cell = out[(out["channel"] == k) & (out["truth"] == truth)]
            text = f"{0.5 * (lo[k] + hi[k]):.2f}       {truth:8s}"
            for rule in ("fixed", "free_lsq", *RULES):
                d = cell[rule] - cell["injected"]
                text += f"  {d.mean():+6.1f} +- {d.std() / np.sqrt(len(d)):4.1f}"
                if rule in RULES:
                    held = (cell[rule + "_p16"] <= cell["injected"]) & (cell["injected"] <= cell[rule + "_p84"])
                    text += f" [{held.mean():.2f}]"
            print(text)
    print("scatter of fitted minus injected over the draws (ppm), all channels, by truth:")
    for truth in ("model", "shifted"):
        cell = out[out["truth"] == truth]
        print(
            f"  {truth:8s} "
            + "  ".join(f"{rule} {np.std(cell[rule] - cell['injected']):.1f}" for rule in ("fixed", "free_lsq", *RULES))
        )


if __name__ == "__main__":
    main()
