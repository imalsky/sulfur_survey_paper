"""Does the error matrix count the MIRI Gaussian process twice, and how far do the bins share its slow noise?

usage: miri_gp.py FOLDER...   (Eureka! Python, PYTHONPATH=code/reduction_pipeline; a FOLDER is a visit reduced with the
final recipe, whose light curves have the Gaussian process)

Each bin's fit is linearised about its median: a depth, a level, a slope and the ramp, under white noise plus the fitted
Matern-3/2 process. That gives the weights of the depth on the light curve, and so the share of the depth's variance
that is slow noise. The correlation of the depths is then the white share times the correlation of the residuals (the
matrix of shared_noise.py) plus the slow share times the correlation of the process's own series.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import ascii as ascii_table
from shared_noise import residual_correlation, smooth

N_TIMES = 900  # the light curves are binned to about this many points
HOURS = 24.0
PPM = 1e6


def matern(t, length):
    """Return the unit Matern-3/2 covariance [ntime, ntime]."""
    r = np.sqrt(3) * np.abs(np.subtract.outer(t, t)) / length
    return (1 + r) * np.exp(-r)


def slope_error(wl, sigma, correlation):
    """Return the error of a straight slope through the bins."""
    x = (wl - wl.min()) / np.ptp(wl) - 0.5
    design = np.stack([np.ones_like(x), x], 1)
    return np.sqrt(np.linalg.inv(design.T @ np.linalg.solve(correlation * np.outer(sigma, sigma), design))[1, 1])


for visit in map(Path, sys.argv[1:]):
    folder = visit / "mirimage/Stage5_sci"
    files = sorted(folder.glob("chunk*/S5_*/*/S5_*_Table_Save_ch*.txt"), key=lambda f: int(f.stem.rsplit("ch", 1)[1]))
    tables = [ascii_table.read(f, format="ecsv") for f in files]
    get = lambda name: np.array([np.ma.filled(np.ma.asarray(t[name], float), np.nan) for t in tables])  # noqa: B023, E731
    fits = [
        pd.read_csv(f.with_name(f"S5_emcee_fitparams_ch{f.stem.rsplit('ch', 1)[1]}.csv"), index_col="Parameter")
        for f in files
    ]
    par = pd.DataFrame([f["50th"] for f in fits]).reset_index(drop=True)
    sigma = 2 * par["rp"].to_numpy() * np.array([f.loc["rp", "84th"] - f.loc["rp", "16th"] for f in fits]) / 2
    white, slow, astro = get("residuals"), np.nan_to_num(get("GP")), np.nan_to_num(get("astrophysical model"), nan=1.0)
    time, wl = np.nanmedian(get("time"), 0), np.nanmedian(get("wavelength"), 1)
    step = max(1, white.shape[1] // N_TIMES)
    size = white.shape[1] // step
    binned = lambda a: np.nanmean(a[..., : size * step].reshape(*a.shape[:-1], size, step), -1)  # noqa: B023, E731
    t = binned(time)
    white_share = []
    for k in range(len(files)):
        dip = binned(1 - astro[k]) / par["rp"][k] ** 2
        design = np.stack([-dip, np.ones(size), (t - t.mean()) / np.ptp(t), np.exp(-par["r1"][k] * (t - t[0]))], 1)
        noise = np.nanvar(white[k]) / step
        cov = np.exp(par["A"][k]) * matern(t, np.exp(par["m"][k])) + noise * np.eye(size)
        solved = np.linalg.solve(cov, design)
        weights = np.linalg.solve(design.T @ solved, solved.T)[0]
        white_share.append(noise * weights @ weights / (weights @ cov @ weights))
    white_share = np.array(white_share)
    ours, with_slow = smooth(residual_correlation(white)), smooth(residual_correlation(white + slow))
    of_slow = residual_correlation(slow - slow.mean(1, keepdims=True))
    depths = np.sqrt(np.outer(white_share, white_share)) * ours.matrix
    depths += np.sqrt(np.outer(1 - white_share, 1 - white_share)) * smooth(of_slow).matrix
    np.fill_diagonal(depths, 1.0)
    independent = slope_error(wl, sigma, np.eye(len(wl)))
    pair = np.triu_indices(len(wl), 1)
    print(
        f"{visit.name} ({visit.parts[-4]}): depth error {PPM * np.median(sigma):.0f} ppm; slow noise is "
        f"{np.median(1 - white_share):.2f} of its variance (median bin; at most {np.max(1 - white_share):.2f}), time "
        f"scale {HOURS * np.median(np.exp(par['m'])):.1f} h\n"
        f"  correlation of the residuals {ours.shared:.3f} + {ours.local:.3f} exp(-d/{ours.decay_bins}), with the "
        f"process left in {with_slow.shared:.3f} + {with_slow.local:.3f} exp(-d/{with_slow.decay_bins}); mean "
        f"correlation of the process between bins {of_slow[pair].mean():+.2f}\n"
        f"  slope error over that of independent bins: our matrix "
        f"{slope_error(wl, sigma, ours.matrix) / independent:.2f}, process left in "
        f"{slope_error(wl, sigma, with_slow.matrix) / independent:.2f}, slow noise given its own "
        f"correlation {slope_error(wl, sigma, depths) / independent:.2f}",
        flush=True,
    )
