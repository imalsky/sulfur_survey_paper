"""Steps of a white light curve at its exposure boundaries, by linear least squares about the production fit.

usage: gap_steps.py TABLE...   (Eureka! Stage 5 "Table_Save" files of one detector, the white one first)
A boundary is a time gap of more than GAP_FACTOR cadences in the first table; the others use its boundaries,
since a run of masked points leaves a gap of its own. About the fitted model m = transit * baseline, the
residual is fitted with a change of depth (the transit's shape scaled), a line, and one step per boundary;
errors are scaled to the scatter of the fit. Prints each step with its error, and the depth change that the
steps cause: the fitted depth change with the steps minus the one without them. Last, over the tables after
the first (the bins, in wavelength order): each boundary's weighted mean step, the chi-square of the bins'
steps about it, and the weighted trend from the first bin to the last.
"""

import sys

import numpy as np
from astropy.table import Table

GAP_FACTOR = 3.0
PPM = 1e6


def solve(columns: list[np.ndarray], y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the least-squares coefficients of y on the columns and their errors, scaled to the scatter."""
    design = np.column_stack(columns)
    coef, *_ = np.linalg.lstsq(design, y, rcond=None)
    resid = y - design @ coef
    cov = np.linalg.inv(design.T @ design) * np.sum(resid**2) / (y.size - coef.size)
    return coef, np.sqrt(np.diag(cov))


bin_steps, bin_errors, bin_shifts = [], [], []
for path in sys.argv[1:]:
    table = Table.read(path, format="ascii.ecsv")
    names = ("time", "lcdata", "astrophysical model", "model")
    cols = [np.ma.filled(np.ma.asarray(table[name], dtype=np.float64), np.nan) for name in names]
    keep = np.all(np.isfinite(cols), axis=0)
    time, flux, transit, model = (c[keep] for c in cols)
    baseline = model / transit
    depth = 1.0 - transit.min()
    shape = baseline * (transit - 1.0) / depth  # the change of the model per unit change of depth
    t = time - time.mean()
    if path == sys.argv[1]:
        starts = time[np.flatnonzero(np.diff(time) > GAP_FACTOR * np.median(np.diff(time))) + 1]
    gaps = np.searchsorted(time, starts)
    steps = [(time >= start).astype(float) for start in starts]
    base, base_err = solve([shape, np.ones_like(t), t], flux - model)
    full, full_err = solve([shape, np.ones_like(t), t, *steps], flux - model)
    inside = np.flatnonzero(transit < 1.0)
    print(f"{path.split('/')[-1]}: {time.size} points, depth {PPM * depth:.0f} ppm, transit {inside[0]}-{inside[-1]}")
    for k, g in enumerate(gaps):
        step, err = PPM * full[3 + k], PPM * full_err[3 + k]
        print(
            f"  boundary at point {g} (gap {(time[g] - time[g - 1]) * 86400:.0f} s): step {step:+.0f} +- {err:.0f} ppm"
        )
    print(
        f"  depth change from the steps: {PPM * (full[0] - base[0]):+.1f} ppm; depth error "
        f"{PPM * base_err[0]:.1f} ppm without steps, {PPM * full_err[0]:.1f} ppm with them"
    )
    if path != sys.argv[1]:
        bin_steps.append(full[3:])
        bin_errors.append(full_err[3:])
        bin_shifts.append(full[0] - base[0])

if bin_steps:
    value, error = PPM * np.array(bin_steps), PPM * np.array(bin_errors)
    x = np.arange(value.shape[0]) - 0.5 * (value.shape[0] - 1)
    for k in range(value.shape[1]):
        w = 1.0 / error[:, k] ** 2
        mean = np.sum(w * value[:, k]) / np.sum(w)
        chi2 = np.sum(w * (value[:, k] - mean) ** 2)
        trend = (x[-1] - x[0]) * np.sum(w * x * (value[:, k] - mean)) / np.sum(w * x * x)
        trend_err = (x[-1] - x[0]) / np.sqrt(np.sum(w * x * x))
        worst = np.max(np.abs(value[:, k] / error[:, k]))
        print(
            f"boundary {k + 1} over {x.size} bins: mean step {mean:+.0f} +- {1 / np.sqrt(np.sum(w)):.0f} ppm, "
            f"chi-square {chi2:.1f} for {x.size - 1}, trend {trend:+.0f} +- {trend_err:.0f} ppm, "
            f"largest {worst:.1f} sigma"
        )
    shifts = PPM * np.array(bin_shifts)
    print(
        f"depth change of the bins from the steps: median {np.median(shifts):+.0f} ppm, sd {shifts.std(ddof=1):.0f} ppm"
    )
