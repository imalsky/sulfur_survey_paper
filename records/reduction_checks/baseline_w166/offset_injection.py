"""Known-answer test of the published WASP-166b fit model: does a posterior median with free limb darkening
return an injected depth?

usage: offset_injection.py LCDATA_H5 PUBLISHED_CSV OUT_CSV NPROC
Each channel gets a synthetic light curve on the visit's own time stamps and mask: a batman transit at the
published orbit with the published depth of that bin and the model's limb-darkening coefficients, times a flat
baseline, plus white noise at the scatter of the real channel about its least-squares fit. It is then fitted as
offset_sampler.py fits the real one (u1 and u2 uniform in 0-1, the published priors) and by least squares. The
truth is known, so the mean of fitted minus injected is the bias of each estimator if the model's coefficients
are right.
"""

import multiprocessing
import pathlib
import sys

import numpy as np
import pandas as pd
import xarray as xr
from offset_ladder import EDGE_TOL_UM, PPM, PUBLISHED_ORBIT, fit, transit
from offset_sampler import sample

SEED = 20261217


def inject(args) -> tuple[int, float, float, float, float, float]:
    """Return channel, injected depth, least-squares depth and the 50th, 16th, 84th sampled percentiles (ppm)."""
    k, time, flux, err, decor, rp, ld = args
    sol, _ = fit(time, flux, err, PUBLISHED_ORBIT, None, decor)
    good = np.isfinite(flux)
    noise = np.sqrt(np.mean(sol.fun**2)) * err[good]
    params, model = transit(time[good], PUBLISHED_ORBIT)
    params.rp, params.u = rp, list(ld)
    synthetic = np.full(flux.shape, np.nan)
    synthetic[good] = model.light_curve(params) + noise * np.random.default_rng(SEED + k).standard_normal(noise.size)
    _, lsq, mid, lo, hi = sample((k, time, synthetic, err, decor))
    return k, rp**2 * PPM, lsq, mid, lo, hi


def main() -> None:
    """Inject, fit every channel, write the table and print the bias of both estimators."""
    lc_file, pub_file, out_file = (pathlib.Path(a) for a in sys.argv[1:4])
    with xr.open_dataset(lc_file, engine="h5netcdf") as ds:
        time = ds["time"].to_numpy()
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        err = ds["err"].to_numpy()
        model_ld = ds["exotic-ld_quad"].to_numpy()
        decor = [ds[k].to_numpy() - np.nanmean(ds[k].to_numpy()) for k in ("centroid_y", "centroid_sy")]
        lo, hi = ds["wave_low"].to_numpy(), ds["wave_hi"].to_numpy()
    scale = np.nanmedian(flux, axis=1, keepdims=True)
    flux, err = flux / scale, err / scale
    pub = pd.read_csv(pub_file)
    rp = []
    for a, b in zip(lo, hi):
        m = np.flatnonzero((np.abs(pub["wave_low"] - a) < EDGE_TOL_UM) & (np.abs(pub["wave_hig"] - b) < EDGE_TOL_UM))
        if len(m) != 1:
            raise ValueError(f"{pub_file.name}: bin {a}-{b} um matches {len(m)} published bins")
        rp.append(float(pub["rp/rs"].to_numpy()[m[0]]))
    jobs = [(k, time, flux[k], err[k], decor, rp[k], model_ld[k]) for k in range(len(lo))]
    with multiprocessing.Pool(int(sys.argv[4])) as pool:
        rows = sorted(pool.map(inject, jobs, chunksize=1))
    out = pd.DataFrame(rows, columns=["channel", "injected_ppm", "lsq_ppm", "median_ppm", "p16_ppm", "p84_ppm"])
    out.insert(1, "wave_low", lo)
    out.insert(2, "wave_hig", hi)
    out.to_csv(out_file, index=False, float_format="%.3f")

    wave = 0.5 * (lo + hi)
    x = wave - wave.mean()
    sigma = 0.5 * (out["p84_ppm"] - out["p16_ppm"]).to_numpy()
    print(f"{len(out)} channels, one noise draw each; median error of a sampled depth {np.median(sigma):.1f} ppm")
    for column, label in (("lsq_ppm", "least squares"), ("median_ppm", "posterior median")):
        d = (out[column] - out["injected_ppm"]).to_numpy()
        coef, cov = np.polyfit(x, d, 1, cov=True)
        red = d[wave > np.median(wave)]
        blue = d[wave <= np.median(wave)]
        print(
            f"{label} minus injected: mean {d.mean():+.1f} +- {d.std() / np.sqrt(d.size):.1f} ppm, "
            f"slope {coef[0]:+.1f} +- {np.sqrt(cov[0, 0]):.1f} ppm/um; blue half {blue.mean():+.1f}, "
            f"red half {red.mean():+.1f} ppm"
        )


if __name__ == "__main__":
    main()
