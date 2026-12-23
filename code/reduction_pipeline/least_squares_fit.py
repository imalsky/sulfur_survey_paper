"""Least-squares fits of a visit's binned light curves, the fast second opinion on Eureka!'s Stage 5 samplers.

compare.py uses them twice on a detector with no exponential ramp: on the published bins, for the pass bar, and on the
science bins, to check the sampled spectrum. The model is Stage 5's: a batman transit with the orbit and the limb
darkening held, times a line in time, times one flux step per tilt event. A ramp is not fitted here: its rate trades
with the depth, so the best fit and the median of the samples differ (extensive_methods.md, "Pass bar").
"""

from pathlib import Path

import batman
import h5py
import numpy as np
import pandas as pd
from reduce import channel_fit, lc_file, needs_sampler, removed_ranges
from scipy.optimize import least_squares

RP_START = 0.1
FIT_TOL = 1e-12  # relative; the depth is then converged far below 0.01 ppm


def fit_light_curve(
    t: np.ndarray, flux: np.ndarray, err: np.ndarray, orbit: dict, u: np.ndarray, step_times: list[float]
) -> tuple[float, float, float]:
    """Fit one light curve with Rp/R*, a line in time and the size of each flux step free.

    Parameters
    ----------
    t : ndarray [n]
        Mid-times, BMJD_TDB days.
    flux, err : ndarray [n]
        Flux and its error, any one unit.
    orbit : dict
        t0 (BMJD_TDB), per (days), a (a/R*) and inc (degrees), all held.
    u : ndarray [2]
        Quadratic limb-darkening coefficients, held.
    step_times : list of float
        First time after each tilt event, BMJD_TDB days.

    Returns
    -------
    tuple of float
        Rp/R*, its error scaled by the scatter of the residuals, and that scatter over the given errors.
    """
    scale = np.median(flux)
    f, e = flux / scale, err / scale
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = orbit["t0"], orbit["per"], orbit["a"], orbit["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = RP_START, "quadratic", [float(x) for x in u]
    transit = batman.TransitModel(q, t)
    x = t - t.mean()
    after = [t >= ts for ts in step_times]

    def residuals(p: np.ndarray) -> np.ndarray:
        q.rp = p[0]
        model = transit.light_curve(q) * (p[1] + p[2] * x)
        for size, late in zip(p[3:], after, strict=True):
            model = model * np.where(late, 1.0 + size, 1.0)
        return (model - f) / e

    start = np.array([RP_START, 1.0, 0.0] + [0.0] * len(after))
    lower = np.array([0.0] + [-np.inf] * (start.size - 1))
    sol = least_squares(
        residuals, start, bounds=(lower, np.inf), x_scale="jac", xtol=FIT_TOL, ftol=FIT_TOL, gtol=FIT_TOL
    )
    if not sol.success:
        raise RuntimeError(f"the least-squares fit did not converge: {sol.message}")
    scatter = float(np.sqrt(2 * sol.cost / (t.size - start.size)))
    return float(sol.x[0]), scatter * float(np.sqrt(np.linalg.inv(sol.jac.T @ sol.jac)[0, 0])), scatter


def fit_channels(s: dict, topdir: Path, variant: str, orbit: dict) -> pd.DataFrame:
    """Fit every bin of one detector and grid at the orbit Stage 5 holds (reduce.channel_fit).

    Parameters
    ----------
    s : dict
        The detector's settings (reduce.load_settings).
    topdir : Path
        The visit's product folder.
    variant : str
        The grid: "sci" or "pub".
    orbit : dict
        The visit's orbit.json.

    Returns
    -------
    DataFrame
        One row per bin, in channel order: ch, rp, err_lo, err_hi, scatter_mult, wave_low and wave_hig (um), as
        compare.fitted_rp gives them for the sampled fits.
    """
    det = s["detector"]
    if needs_sampler(s):
        raise ValueError(f"{s['target']} {det}: least squares does not hold this visit's model; use the sampled fits")
    with h5py.File(lc_file(topdir, det, variant), "r") as h:
        t, flux, err, ld = (np.asarray(h[k][:], dtype=np.float64) for k in ("time", "data", "err", "exotic-ld_quad"))
        masked = np.asarray(h["mask"][:]) != 0
    edges = np.atleast_2d(np.loadtxt(topdir / det / f"bins_{variant}.txt"))
    if len(flux) != len(edges):
        raise ValueError(f"{det} {variant}: {len(flux)} light curves for {len(edges)} bins; rerun Stage 4")
    _, kept = removed_ranges(s, topdir, t)
    o = channel_fit(s, orbit)
    held = {"t0": o["time_offset"] + o["t0_rel"], "per": s["period"], "a": o["a_value"], "inc": o["inc_value"]}
    step_times = [t[e["first_integration"]] for e in s["tilt_events"]]
    rows = []
    for ch in range(len(flux)):
        good = kept & np.logical_not(masked[ch]) & np.isfinite(flux[ch]) & np.isfinite(err[ch]) & (err[ch] > 0)
        rp, rp_err, scatter = fit_light_curve(t[good], flux[ch][good], err[ch][good], held, ld[ch], step_times)
        rows.append({"ch": ch, "rp": rp, "err_lo": rp_err, "err_hi": rp_err, "scatter_mult": scatter})
    return pd.DataFrame(rows).assign(wave_low=edges[:, 0], wave_hig=edges[:, 1])
