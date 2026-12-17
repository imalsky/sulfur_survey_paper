"""Split the WASP-166b offset against Mayo et al. 2025 into its parts, on the driver's own light curves.

usage: offset_ladder.py LCDATA_H5 ORBIT_JSON STAGE5_PUB_DIR PUBLISHED_CSV
  LCDATA_H5       the driver's Stage 4 light curves on the published bins
  ORBIT_JSON      the driver's white-light orbit of the visit
  STAGE5_PUB_DIR  the driver's channel fits on the published bins (chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv)
  PUBLISHED_CSV   the pass-bar reference table (rp/rs with bin edges)

Every channel is fitted by least squares with a batman transit times a line in time. One thing changes per
rung, from the survey's recipe to the published one: the orbit held fixed, limb darkening fixed or free, and
the trace position and width terms. The white light curve is fitted the same way with the orbit free. Offsets
and slopes use the weights of the pass bar (1/sigma^2, sigma the quadrature sum of the driver's emcee error and
the published error), so the rungs differ only in the depths.
"""

import json
import pathlib
import sys

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

PERIOD = 5.44354215  # days, the published fit-parameter file
PUBLISHED_ORBIT = (11.57, 88.40, 60325.721300)  # a/R*, inclination (deg), mid-transit (BMJD_TDB), the same file
PPM = 1e6
EDGE_TOL_UM = 1e-5


def transit(time: np.ndarray, orbit: tuple[float, float, float]) -> tuple[batman.TransitParams, batman.TransitModel]:
    """Return batman's parameter set and model for a circular orbit (a/R*, inclination in deg, mid-transit)."""
    params = batman.TransitParams()
    params.a, params.inc, params.t0 = orbit
    params.per, params.rp, params.ecc, params.w = PERIOD, 0.054, 0.0, 90.0
    params.limb_dark, params.u = "quadratic", [0.1, 0.1]
    return params, batman.TransitModel(params, time)


def fit(time, flux, err, orbit, ld, decor, free_orbit=False):
    """Fit one light curve by least squares and return the solution, its names and the residuals.

    ld is (u1, u2) held fixed, or None for both free in 0-1. decor is a list of mean-subtracted series, each
    with a free linear coefficient (the published trace position and width terms). With free_orbit the orbit
    (a/R*, inclination, mid-transit) is fitted from the starting values in orbit.
    """
    good = np.isfinite(flux)
    t, f, e = time[good], flux[good], err[good]
    params, model = transit(t, orbit)
    names, start, lower, upper = ["rp", "c0", "c1"], [0.054, 1.0, 0.0], [0.0, 0.9, -1.0], [0.5, 1.1, 1.0]
    if ld is None:
        names += ["u1", "u2"]
        start, lower, upper = start + [0.1, 0.1], lower + [0.0, 0.0], upper + [1.0, 1.0]
    for k in range(len(decor)):
        names.append(f"d{k}")
        start, lower, upper = start + [0.0], lower + [-10.0], upper + [10.0]
    if free_orbit:
        names += ["a", "inc", "t0"]
        start, lower, upper = (
            start + list(orbit),
            lower + [5.0, 80.0, orbit[2] - 0.01],
            upper + [20.0, 90.0, orbit[2] + 0.01],
        )
    series = [d[good] for d in decor]
    centre = t.mean()

    def resid(p):
        v = dict(zip(names, p))
        params.rp = v["rp"]
        params.u = list(ld) if ld is not None else [v["u1"], v["u2"]]
        if free_orbit:
            params.a, params.inc, params.t0 = v["a"], v["inc"], v["t0"]
        lc = model.light_curve(params) * (v["c0"] + v["c1"] * (t - centre))
        for k, s in enumerate(series):
            lc = lc * (1.0 + v[f"d{k}"] * s)
        return (lc - f) / e

    sol = least_squares(resid, start, bounds=(lower, upper), x_scale="jac")
    return sol, names


def offset_and_slope(wave, diff, sigma):
    """Weighted mean, slope (ppm/um) with two errors, and scatter after the mean of a depth difference in ppm.

    The first slope error takes sigma as it is, as the pass bar does. The second scales it by the scatter about
    the line: the two reductions share their photons, so sigma overstates the noise of their difference.
    """
    w = 1.0 / sigma**2
    mean = np.average(diff, weights=w)
    x = wave - wave.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1.0 / sigma, cov="unscaled")
    scaled = np.polyfit(x, diff, 1, w=1.0 / sigma, cov=True)[1]
    rms = np.sqrt(np.average((diff - mean) ** 2, weights=w))
    return mean, coef[0], np.sqrt(cov[0, 0]), np.sqrt(scaled[0, 0]), rms


def emcee_depths(folder: pathlib.Path, nchan: int) -> tuple[np.ndarray, np.ndarray]:
    """Depth and error (ppm) of every channel from the driver's emcee fit files."""
    out = {}
    for f in folder.glob("chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        rp = t.loc["rp", "50th"]
        out[int(f.stem.rsplit("_ch", 1)[1])] = (rp**2 * PPM, rp * (t.loc["rp", "84th"] - t.loc["rp", "16th"]) * PPM)
    if sorted(out) != list(range(nchan)):
        raise ValueError(f"{folder}: {len(out)} fitted channels for {nchan} light curves")
    val = np.array([out[k] for k in range(nchan)])
    return val[:, 0], val[:, 1]


def main() -> None:
    """Run the ladder and the white-light fits, and print both tables."""
    lc_file, orbit_file, stage5, pub_file = (pathlib.Path(a) for a in sys.argv[1:5])
    with xr.open_dataset(lc_file, engine="h5netcdf") as ds:
        time = ds["time"].to_numpy()
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
        err = ds["err"].to_numpy()
        white = np.where(ds["mask_white"].to_numpy().astype(bool), np.nan, ds["flux_white"].to_numpy())
        white_err = ds["err_white"].to_numpy()
        model_ld = ds["exotic-ld_quad"].to_numpy()
        model_ld_white = ds["exotic-ld_quad_white"].to_numpy()[0]
        decor = [ds[k].to_numpy() - np.nanmean(ds[k].to_numpy()) for k in ("centroid_y", "centroid_sy")]
        lo, hi = ds["wave_low"].to_numpy(), ds["wave_hi"].to_numpy()
    scale = np.nanmedian(flux, axis=1, keepdims=True)
    flux, err = flux / scale, err / scale
    white_scale = np.nanmedian(white)
    white, white_err = white / white_scale, white_err / white_scale
    wave = 0.5 * (lo + hi)

    own = json.loads(orbit_file.read_text())["detectors"]["nrs1"]
    survey_orbit = (own["a_rs"], own["inc"], own["t0_bmjd"])

    pub = pd.read_csv(pub_file)
    rows = []
    for a, b in zip(lo, hi):
        m = np.flatnonzero((np.abs(pub["wave_low"] - a) < EDGE_TOL_UM) & (np.abs(pub["wave_hig"] - b) < EDGE_TOL_UM))
        if len(m) != 1:
            raise ValueError(f"{pub_file.name}: bin {a}-{b} um matches {len(m)} published bins")
        rows.append(m[0])
    pub = pub.loc[rows]
    pub_rp = pub["rp/rs"].to_numpy()
    pub_depth = pub_rp**2 * PPM
    pub_err = pub_rp * (pub["rp/rs_err_low"].to_numpy() + pub["rp/rs_err_hih"].to_numpy()) * PPM
    mc_depth, mc_err = emcee_depths(stage5, len(wave))
    sigma = np.hypot(mc_err, pub_err)

    def impact(orbit):
        return orbit[0] * np.cos(np.radians(orbit[1]))

    print(f"{len(wave)} channels, {wave[0]:.3f}-{wave[-1]:.3f} um, {time.size} integrations")
    print(f"survey orbit    a/R* {survey_orbit[0]:.3f}, inc {survey_orbit[1]:.3f} deg, b {impact(survey_orbit):.3f}")
    print(
        f"published orbit a/R* {PUBLISHED_ORBIT[0]:.3f}, inc {PUBLISHED_ORBIT[1]:.3f} deg, "
        f"b {impact(PUBLISHED_ORBIT):.3f}"
    )
    print("\nrung                                               offset   slope +- err (scaled err)  rms after offset")
    print("                                                    (ppm)    (ppm/um)                  (ppm)")

    def report(label, depth):
        mean, slope, slope_err, scaled_err, rms = offset_and_slope(wave, depth - pub_depth, sigma)
        print(f"{label:50s} {mean:+7.1f}  {slope:+6.1f} +- {slope_err:4.1f} ({scaled_err:4.1f})         {rms:6.1f}")
        return mean

    report("0 driver, emcee (compare.json)", mc_depth)
    rungs = [
        ("1 survey orbit, model limb darkening, line", survey_orbit, False, []),
        ("2 published orbit, model limb darkening", PUBLISHED_ORBIT, False, []),
        ("3 survey orbit, u1 and u2 free", survey_orbit, True, []),
        ("4 published orbit, u1 and u2 free", PUBLISHED_ORBIT, True, []),
        ("5 rung 4 plus trace position and width", PUBLISHED_ORBIT, True, decor),
    ]
    depths, fitted_ld = {}, {}
    for label, orbit, free_ld, series in rungs:
        sols = [fit(time, flux[k], err[k], orbit, None if free_ld else model_ld[k], series) for k in range(len(wave))]
        depths[label[0]] = np.array([s.x[0] ** 2 for s, _ in sols]) * PPM
        if free_ld:
            fitted_ld[label[0]] = np.array([[s.x[n.index("u1")], s.x[n.index("u2")]] for s, n in sols])
        report(label, depths[label[0]])
    d = depths["1"] - mc_depth
    print(f"\nleast squares minus emcee, rung 1: mean {d.mean():+.1f} ppm, scatter {d.std():.1f} ppm")
    for a, b, what in (
        ("2", "1", "orbit, limb darkening fixed"),
        ("4", "3", "orbit, limb darkening free"),
        ("3", "1", "limb darkening free, survey orbit"),
        ("4", "2", "limb darkening free, published orbit"),
        ("5", "4", "trace position and width"),
    ):
        d = depths[a] - depths[b]
        slope = np.polyfit(wave - wave.mean(), d, 1)[0]
        print(
            f"rung {a} minus rung {b} ({what}): mean {d.mean():+.1f} ppm, scatter {d.std():.1f} ppm, "
            f"slope {slope:+.1f} ppm/um"
        )
    u = fitted_ld["4"]
    at_edge = np.sum((u < 0.005) | (u > 0.995), axis=0)
    print(
        f"\nrung 4 fitted coefficients: u1 median {np.median(u[:, 0]):.3f} (model {np.median(model_ld[:, 0]):.3f}), "
        f"u2 median {np.median(u[:, 1]):.3f} (model {np.median(model_ld[:, 1]):.3f}); "
        f"at a bound: u1 {at_edge[0]} and u2 {at_edge[1]} of {len(u)} channels"
    )
    print(f"rung 4 u1 + u2: median {np.median(u.sum(axis=1)):.3f} (model {np.median(model_ld.sum(axis=1)):.3f})")

    print("\nwhite light curve, orbit free (least squares; errors from the Jacobian, scaled by the scatter)")
    print(
        "fit                                       a/R*            inc (deg)        b      "
        "depth (ppm)   u1     u2    chi2"
    )
    for label, ld, series in (
        ("model limb darkening (survey)", model_ld_white, []),
        ("u1 and u2 free", None, []),
        ("u1 and u2 free, position and width", None, decor),
    ):
        sol, names = fit(time, white, white_err, survey_orbit, ld, series, free_orbit=True)
        chi2 = float(np.sum(sol.fun**2))
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * chi2 / (sol.fun.size - len(names))
        v, e = dict(zip(names, sol.x)), dict(zip(names, np.sqrt(np.diag(cov))))
        u1, u2 = (ld[0], ld[1]) if ld is not None else (v["u1"], v["u2"])
        print(
            f"{label:38s} {v['a']:7.3f} +- {e['a']:.3f}  {v['inc']:7.3f} +- {e['inc']:.3f}  "
            f"{v['a'] * np.cos(np.radians(v['inc'])):.3f}  {v['rp'] ** 2 * PPM:8.1f}    {u1:.3f}  {u2:.3f}  {chi2:.0f}"
        )
    print(f"points in the white light curve: {int(np.isfinite(white).sum())}")


if __name__ == "__main__":
    main()
