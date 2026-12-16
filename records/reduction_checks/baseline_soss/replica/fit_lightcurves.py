"""Least-squares fits of the white and R=125 light curves of a SOSS Stage 3 file with the record's fit settings.

usage: python -E -s fit_lightcurves.py STAGE3 OUT.csv --ld-data DIR --spectrace FITS [--transspec CSV]

Light curves come from compare_lightcurves.light_curves (the record's create_lcurves rule). Settings are the record's
Reduction/fit_lcurves.py (read, not run): integration 0 masked; P, ecc 0, omega 90 fixed; batman quadratic transit
divided by (1 + mflux); white fit joint over both orders with t0 uniform, a/Rs and b normal priors, per order p, mflux
~ N(0, 0.1), q1 and q2 free; spectral fits with t0, a, b fixed at the white fit and u1, u2 fixed per bin from
ExoTiC-LD (stagger, nearest grid point as the record's call, custom throughput from the spectrace reference). The
record samples with dynesty and takes depth = mean(p^2); here the posterior mode is found by least squares (Gaussian
priors as extra residuals, uniform priors as bounds) and the jitter sigma_w of each light curve is set after a first
fit so that the reduced chi-square is 1, then the fit is repeated. Depth = p^2, error = 2 p sigma_p from the Jacobian.
Writes one row per light curve; --transspec also compares the bin depths with the record's transspec.csv.
"""

import argparse
import csv
import logging
import sys
from pathlib import Path

import batman
import numpy as np
from astropy import units as u
from astropy.io import fits
from compare_lightcurves import light_curves, times
from scipy.optimize import least_squares

# Record's fit_lcurves.py lines 33-50 (Mancini et al. 2018, Kokori et al. 2022).
RS, D_RS = 0.679, 0.013  # R_sun
TEFF, LOGG, M_H = 4665.0, 4.614, -0.20
A_AU, D_A_AU = 0.03767, 0.00063
INC, D_INC = 89.10, 0.24  # deg
PERIOD = 3.21305751  # d
T0_BOUNDS = (60115.3, 60115.6)  # line 63
P_BOUNDS = (0.01, 0.9)  # lines 70, 83
MFLUX_SIGMA = 0.1  # lines 72, 85
JITTER_PPM = (0.1, 10000.0)  # sigma_w loguniform bounds, lines 73, 86
PPM = 1e-6
WAVE_MATCH_UM = 1e-6  # bin centres of transspec.csv and ours must agree to this
START = {"p": 0.12, "mflux": 0.0, "q1": 0.3, "q2": 0.3}  # least-squares starting values

log = logging.getLogger("fit_lightcurves")


def priors_ab() -> tuple[float, float, float, float]:
    """Return a/Rs, its error, b and its error as the record derives them (linear propagation, as `uncertainties`)."""
    k = float((1 * u.au / u.Rsun).decompose())
    ar = A_AU / RS * k
    d_ar = ar * np.hypot(D_A_AU / A_AU, D_RS / RS)
    ci, si = np.cos(np.radians(INC)), np.sin(np.radians(INC))
    b = ar * ci
    d_b = np.sqrt((ci * k / RS * D_A_AU) ** 2 + (b / RS * D_RS) ** 2 + (ar * si * np.radians(D_INC)) ** 2)
    return ar, d_ar, b, d_b


def transit(t: np.ndarray, t0: float, ar: float, b: float, p: float, u1: float, u2: float) -> np.ndarray:
    """Return the batman quadratic transit light curve (circular orbit, omega 90)."""
    pars = batman.TransitParams()
    pars.per, pars.t0, pars.a, pars.rp = PERIOD, t0, ar, p
    pars.inc = float(np.degrees(np.arccos(b / ar)))
    pars.ecc, pars.w, pars.limb_dark, pars.u = 0.0, 90.0, "quadratic", [u1, u2]
    return batman.TransitModel(pars, t).light_curve(pars)


def q_to_u(q1: float, q2: float) -> tuple[float, float]:
    """Kipping (2013) q1, q2 to quadratic u1, u2."""
    s = np.sqrt(q1)
    return 2 * s * q2, s * (1 - 2 * q2)


def white_fit(t: np.ndarray, lcs: dict[int, tuple[np.ndarray, np.ndarray]]) -> dict[str, float]:
    """Fit both orders' white light curves jointly; return the best values, errors and jitters."""
    ar0, d_ar, b0, d_b = priors_ab()
    names = ["t0", "a", "b"] + [f"{k}_{o}" for o in lcs for k in ("p", "mflux", "q1", "q2")]
    lo = [T0_BOUNDS[0], 1.0, 0.0] + [P_BOUNDS[0], -np.inf, 0.0, 0.0] * len(lcs)
    hi = [T0_BOUNDS[1], np.inf, 1.0] + [P_BOUNDS[1], np.inf, 1.0, 1.0] * len(lcs)
    x0 = [float(np.mean(T0_BOUNDS)), ar0, b0] + [START[k] for k in ("p", "mflux", "q1", "q2")] * len(lcs)
    jit = dict.fromkeys(lcs, 0.0)

    def resid(x: np.ndarray) -> np.ndarray:
        out = [(x[1] - ar0) / d_ar, (x[2] - b0) / d_b]
        for i, (o, (f, e)) in enumerate(lcs.items()):
            p, mflux, q1, q2 = x[3 + 4 * i : 7 + 4 * i]
            model = transit(t, x[0], x[1], x[2], p, *q_to_u(q1, q2)) / (1 + mflux)
            out += [*((f - model) / np.hypot(e, jit[o])), mflux / MFLUX_SIGMA]
        return np.array(out)

    t0_grid = np.linspace(*T0_BOUNDS, 31)  # coarse start for t0: the transit occupies a small part of the prior
    x0[0] = float(t0_grid[np.argmin([np.sum(resid(np.array([g, *x0[1:]])) ** 2) for g in t0_grid])])
    fit = least_squares(resid, x0, bounds=(lo, hi), x_scale="jac")
    for i, (o, (f, e)) in enumerate(lcs.items()):
        p, mflux, q1, q2 = fit.x[3 + 4 * i : 7 + 4 * i]
        r = f - transit(t, *fit.x[:3], p, *q_to_u(q1, q2)) / (1 + mflux)
        jit[o] = float(np.clip(np.sqrt(max(np.var(r) - np.mean(e**2), 0.0)), *np.array(JITTER_PPM) * PPM))
    fit = least_squares(resid, fit.x, bounds=(lo, hi), x_scale="jac")
    err = np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)))
    out = {n: float(v) for n, v in zip(names, fit.x, strict=True)}
    out |= {f"{n}_err": float(v) for n, v in zip(names, err, strict=True)}
    out |= {f"jitter_ppm_{o}": jit[o] / PPM for o in lcs}
    return out


def bin_fit(t: np.ndarray, f: np.ndarray, e: np.ndarray, geom: tuple[float, float, float], ld: tuple[float, float]
            ) -> tuple[float, float, float, float]:  # fmt: skip
    """Fit p and mflux of one light curve with geometry and limb darkening fixed; return p, its error, mflux, jitter."""
    jit = 0.0

    def resid(x: np.ndarray) -> np.ndarray:
        model = transit(t, *geom, x[0], *ld) / (1 + x[1])
        return np.append((f - model) / np.hypot(e, jit), x[1] / MFLUX_SIGMA)

    bounds = ([P_BOUNDS[0], -np.inf], [P_BOUNDS[1], np.inf])
    fit = least_squares(resid, [START["p"], START["mflux"]], bounds=bounds, x_scale="jac")
    r = f - transit(t, *geom, fit.x[0], *ld) / (1 + fit.x[1])
    jit = float(np.clip(np.sqrt(max(np.var(r) - np.mean(e**2), 0.0)), *np.array(JITTER_PPM) * PPM))
    fit = least_squares(resid, fit.x, bounds=bounds, x_scale="jac")
    err = np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)))
    return float(fit.x[0]), float(err[0]), float(fit.x[1]), jit / PPM


def ld_coeffs(ld_data: Path, spectrace: Path) -> dict[int, object]:
    """Return per order a function of a bin's [low, high] in um giving ExoTiC-LD quadratic u1, u2 (record 385-409)."""
    from exotic_ld import StellarLimbDarkening  # noqa: PLC0415

    sld = StellarLimbDarkening(M_H, TEFF, LOGG, "stagger", str(ld_data), verbose=2)
    funcs = {}
    with fits.open(spectrace) as hdul:
        for order in (1, 2):
            wave, thpt = hdul[order].data["WAVELENGTH"] * 1e4, hdul[order].data["THROUGHPUT"]
            funcs[order] = lambda lo, hi, w=wave, th=thpt: sld.compute_quadratic_ld_coeffs([lo * 1e4, hi * 1e4],
                                                                                       "custom", w, th)  # fmt: skip
    return funcs


def compare_transspec(rows: list[dict[str, float]], path: Path) -> None:
    """Log per order the depth differences against the record's transspec.csv, in ppm and in its errors."""
    ref = np.loadtxt(path, delimiter=",")
    for order in (1, 2):
        r = ref[ref[:, 4] == order]
        ours = [x for x in rows if x["order"] == order and x["kind"] == "bin"]
        wave = np.array([x["wave_um"] for x in ours])
        if wave.size != len(r) or not np.allclose(np.sort(wave), np.sort(r[:, 0]), atol=WAVE_MATCH_UM, rtol=0):
            raise SystemExit(f"order {order}: our {wave.size} bins do not match the {len(r)} of {path}")
        r = r[np.argsort(r[:, 0])]
        d = np.array([x["depth_ppm"] for x in sorted(ours, key=lambda x: x["wave_um"])]) - r[:, 2] / PPM
        z = d / (r[:, 3] / PPM)
        log.info("order %d vs transspec: depth diff median %.1f ppm, median |diff| %.1f ppm, max |diff| %.1f ppm; "
                 "in record errors median %.2f, median |.| %.2f, max |.| %.2f; record error median %.1f ppm",
                 order, np.median(d), np.median(np.abs(d)), np.max(np.abs(d)), np.median(z), np.median(np.abs(z)),
                 np.max(np.abs(z)), np.median(r[:, 3]) / PPM)  # fmt: skip


def main() -> None:
    """Fit the white light curves, then every bin, write the rows and optionally compare with transspec.csv."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage3", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--ld-data", type=Path, required=True, help="ExoTiC-LD data folder (holds stagger/)")
    parser.add_argument("--spectrace", type=Path, required=True, help="jwst_niriss_spectrace_0023.fits")
    parser.add_argument("--transspec", type=Path, help="the record's fit_lcurves/transspec.csv")
    args = parser.parse_args()
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(message)s", force=True)
    lc, t = light_curves(args.stage3), times(args.stage3)
    mask = np.ones(t.size, dtype=bool)
    mask[0] = False  # record's MASK, fit_lcurves.py lines 16-17
    white = white_fit(t[mask], {o: (lc[o]["white"][mask], lc[o]["white_err"][mask]) for o in (1, 2)})
    log.info("white fit: %s", {k: round(v, 6) for k, v in white.items()})
    rows = [{"kind": "white", "order": o, "wave_um": np.nan, "half_width_um": np.nan,
             "depth_ppm": white[f"p_{o}"] ** 2 / PPM, "err_ppm": 2 * white[f"p_{o}"] * white[f"p_{o}_err"] / PPM,
             "mflux": white[f"mflux_{o}"], "jitter_ppm": white[f"jitter_ppm_{o}"], "u1": np.nan, "u2": np.nan}
            for o in (1, 2)]  # fmt: skip
    geom = (white["t0"], white["a"], white["b"])
    ld = ld_coeffs(args.ld_data, args.spectrace)
    for o in (1, 2):
        for j, (lo, hi) in enumerate(zip(lc[o]["wave_low"], lc[o]["wave_high"], strict=True)):
            u1, u2 = ld[o](lo, hi)
            p, dp, mflux, jit = bin_fit(t[mask], lc[o]["binned"][mask, j], lc[o]["binned_err"][mask, j], geom, (u1, u2))
            rows.append({"kind": "bin", "order": o, "wave_um": (lo + hi) / 2, "half_width_um": (hi - lo) / 2,
                         "depth_ppm": p**2 / PPM, "err_ppm": 2 * p * dp / PPM, "mflux": mflux, "jitter_ppm": jit,
                         "u1": u1, "u2": u2})  # fmt: skip
    with args.out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    log.info("wrote %d rows to %s", len(rows), args.out)
    if args.transspec is not None:
        compare_transspec(rows, args.transspec)


if __name__ == "__main__":
    main()
