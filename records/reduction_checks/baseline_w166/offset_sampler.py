"""Posterior median against least squares for the published WASP-166b fit model, on the driver's light curves.

usage: offset_sampler.py LCDATA_H5 PUBLISHED_CSV OUT_CSV NPROC
The model and priors are those of the published fit-parameter file (Mayo et al. 2025): the orbit fixed, u1 and
u2 uniform in 0-1, a line, trace position and width terms, and an error multiplier. Each channel is fitted by
least squares (rung 5 of offset_ladder.py) and then sampled with emcee from that solution. The published table
is a posterior median, so the difference of the two columns is what the sampler adds to a least-squares depth.
"""

import multiprocessing
import pathlib
import sys

import emcee
import numpy as np
import pandas as pd
import xarray as xr
from offset_ladder import EDGE_TOL_UM, PPM, PUBLISHED_ORBIT, fit, transit

SEED = 20261216
NWALKERS, NBURN, NSTEPS = 32, 1500, 2500
# name: (mean, sigma) of the normal priors in the published file; u1 and u2 are uniform in 0-1
PRIORS = {"rp": (0.053691, 0.01), "c0": (1.0, 0.01), "c1": (0.0, 0.01), "d0": (0.0, 0.1), "d1": (0.0, 10.0)}
MULT_PRIOR = (1.74, 0.75)
# starting scatter of the walkers, in the order rp, c0, c1, u1, u2, d0, d1, error multiplier
WALKER_STEP = np.array([1e-4, 1e-5, 1e-5, 0.01, 0.01, 1e-4, 1e-3, 0.01])
LD_EDGE = 1e-3  # walkers start this far inside the 0-1 bounds of u1 and u2


def sample(args) -> tuple[int, float, float, float, float]:
    """Return channel, least-squares depth, and the 50th, 16th and 84th percentiles of the sampled depth (ppm)."""
    k, time, flux, err, decor = args
    sol, names = fit(time, flux, err, PUBLISHED_ORBIT, None, decor)
    if names != ["rp", "c0", "c1", "u1", "u2", "d0", "d1"]:
        raise ValueError(f"offset_ladder.fit returned the parameters {names}; WALKER_STEP assumes another order")
    good = np.isfinite(flux)
    t, f, e = time[good], flux[good], err[good]
    series = [d[good] for d in decor]
    params, model = transit(t, PUBLISHED_ORBIT)
    centre = t.mean()

    def lnprob(p):
        v = dict(zip(names, p[:-1]))
        mult = p[-1]
        if not (0.0 <= v["u1"] <= 1.0 and 0.0 <= v["u2"] <= 1.0 and v["rp"] > 0.0 and mult > 0.0):
            return -np.inf
        params.rp, params.u = v["rp"], [v["u1"], v["u2"]]
        lc = model.light_curve(params) * (v["c0"] + v["c1"] * (t - centre))
        for j, s in enumerate(series):
            lc = lc * (1.0 + v[f"d{j}"] * s)
        lnp = -0.5 * np.sum(((lc - f) / (mult * e)) ** 2) - f.size * np.log(mult)
        for name, (mean, sigma) in PRIORS.items():
            lnp -= 0.5 * ((v[name] - mean) / sigma) ** 2
        return lnp - 0.5 * ((mult - MULT_PRIOR[0]) / MULT_PRIOR[1]) ** 2

    rng = np.random.default_rng(SEED + k)
    start = np.append(sol.x, np.sqrt(np.mean(sol.fun**2)))
    walkers = start + WALKER_STEP * rng.standard_normal((NWALKERS, start.size))
    walkers[:, 3:5] = np.clip(walkers[:, 3:5], LD_EDGE, 1.0 - LD_EDGE)
    sampler = emcee.EnsembleSampler(NWALKERS, start.size, lnprob)
    sampler.random_state = np.random.RandomState(SEED + k).get_state()
    sampler.run_mcmc(walkers, NBURN + NSTEPS)
    depth = sampler.get_chain(discard=NBURN, flat=True)[:, 0] ** 2 * PPM
    lo, mid, hi = np.percentile(depth, [16, 50, 84])
    return k, sol.x[0] ** 2 * PPM, mid, lo, hi


def main() -> None:
    """Sample every channel, write the table and print the summary."""
    lc_file, pub_file, out_file = (pathlib.Path(a) for a in sys.argv[1:4])
    with xr.open_dataset(lc_file, engine="h5netcdf") as ds:
        time = ds["time"].to_numpy()
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        err = ds["err"].to_numpy()
        decor = [ds[k].to_numpy() - np.nanmean(ds[k].to_numpy()) for k in ("centroid_y", "centroid_sy")]
        lo, hi = ds["wave_low"].to_numpy(), ds["wave_hi"].to_numpy()
    scale = np.nanmedian(flux, axis=1, keepdims=True)
    flux, err = flux / scale, err / scale
    jobs = [(k, time, flux[k], err[k], decor) for k in range(len(lo))]
    with multiprocessing.Pool(int(sys.argv[4])) as pool:
        rows = sorted(pool.map(sample, jobs, chunksize=1))
    out = pd.DataFrame(rows, columns=["channel", "lsq_ppm", "median_ppm", "p16_ppm", "p84_ppm"])
    out.insert(1, "wave_low", lo)
    out.insert(2, "wave_hig", hi)

    pub = pd.read_csv(pub_file)
    idx = []
    for a, b in zip(lo, hi):
        m = np.flatnonzero((np.abs(pub["wave_low"] - a) < EDGE_TOL_UM) & (np.abs(pub["wave_hig"] - b) < EDGE_TOL_UM))
        if len(m) != 1:
            raise ValueError(f"{pub_file.name}: bin {a}-{b} um matches {len(m)} published bins")
        idx.append(m[0])
    pub = pub.loc[idx]
    rp = pub["rp/rs"].to_numpy()
    out["published_ppm"] = rp**2 * PPM
    out["published_err_ppm"] = rp * (pub["rp/rs_err_low"].to_numpy() + pub["rp/rs_err_hih"].to_numpy()) * PPM
    out.to_csv(out_file, index=False, float_format="%.3f")

    d = out["median_ppm"] - out["lsq_ppm"]
    our_err = 0.5 * (out["p84_ppm"] - out["p16_ppm"])
    w = 1.0 / (our_err**2 + out["published_err_ppm"] ** 2)
    wave = 0.5 * (lo + hi)
    print(f"{len(out)} channels, {NWALKERS} walkers, {NSTEPS} steps after {NBURN} of burn-in")
    print(f"posterior median minus least squares: mean {d.mean():+.1f} ppm, scatter {d.std():.1f} ppm")
    for column, label in (("lsq_ppm", "least squares"), ("median_ppm", "posterior median")):
        diff = out[column] - out["published_ppm"]
        mean = np.average(diff, weights=w)
        rms = np.sqrt(np.average((diff - mean) ** 2, weights=w))
        coef, cov = np.polyfit(wave - wave.mean(), diff, 1, w=np.sqrt(w), cov=True)
        print(
            f"{label} minus published: offset {mean:+.1f} ppm, rms after the offset {rms:.1f} ppm, "
            f"slope {coef[0]:+.1f} +- {np.sqrt(cov[0, 0]):.1f} ppm/um (error scaled by the scatter)"
        )
    ratio = our_err / out["published_err_ppm"]
    print(f"error ratio, ours over published: median {ratio.median():.3f}")


if __name__ == "__main__":
    main()
