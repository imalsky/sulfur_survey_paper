"""Depth change of every bin of a planet when its limb darkening comes from another stellar grid.

Use: <Eureka! Python> -E -s grid_depths.py PLANET MODEL_DIR OUT.csv      (PLANET as in targets.toml, "WASP-107b")
The Stage 4 light curves of every visit are fitted by least squares as the driver fits them: the planet's one orbit from
all white light curves, then Rp/R* and the baseline of each bin (the ramp rate held at its white-light value). Each fit
is made with the survey's limb darkening (MPS-ATLAS set 1) and with every alternative, on the same data:
  kurucz    the Kurucz (ATLAS9) grid, interpolated to the star as the survey's is
  stagger   the nearest node of the 3D Stagger grid, where one lies within STAGGER_MAX_DTEFF
  strength  the survey's coefficients times one factor a detector, fitted to the white light with the orbit
Columns: the survey's depth and its least-squares repeat, then for each alternative the depth minus the repeat, with
the orbit refitted (`<name>`) and with the survey's orbit held (`<name>_fixed`). All in ppm.
"""

import functools
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

PAPER = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(PAPER / "code" / "reduction_pipeline"))
import ld_repairs
import planet_orbit
import prefetch_ld
import reduce
from eureka.S4_generate_lightcurves import generate_LD
from exotic_ld.ld_grids import StellarGrids

PPM = 1e6
AA_PER_UM = 1e4
MU_MIN = 0.1  # `minmu` of the Stage 4 templates
STAGGER_MAX_DTEFF = 400.0  # K; GJ 3470's nearest node is 900 K away
STAGGER_SCALE = np.array([1.00, 607.0, 1.54])  # ExoTiC-LD 3.2.1 ld_grids.py: [M/H], Teff, log g
SAME_LD = 2e-4  # largest difference allowed between the coefficients made here and the ones production used
FACTOR_STEP = 1e-2  # of the limb-darkening factor, in the central differences
SAME_EDGE_UM = 1e-4
SAME_ORBIT = 2e-3  # the same for a/R* and the impact parameter
INSTRUMENT = {"F322W2": ("nircam", "F322W2"), "F444W": ("nircam", "F444W"), "MIRI_LRS": ("miri", "LRS"),
              "G395H": ("nirspec", "G395H"), "G395M": ("nirspec", "G395M"), "SOSS": ("niriss", "CLEAR")}  # fmt: skip


def stagger_model(direc, star, rows):
    """Return the Stagger node nearest the star, averaged over the intervals of the survey grid's rows, or None."""
    grid = StellarGrids(*star, "stagger", direc, "", "", "nearest", 0)
    node = grid._stellar_kd_tree.data[grid._stellar_kd_tree.query(grid.x, k=1)[1]] * STAGGER_SCALE
    print(f"stagger node: [M/H] {node[0]:+.1f}, Teff {node[1]:.0f}, log g {node[2]:.1f}; star {star}", flush=True)
    if abs(node[1] - star[1]) > STAGGER_MAX_DTEFF:
        return None
    wave, mus, intensity = grid.get_stellar_data()
    inside = (rows > 5.5e3) & (
        rows < 1.004e5
    )  # angstroms: every fitted bin, up to the survey grid's last row before its gap
    rows = rows[inside]
    edges = np.concatenate(
        [[1.5 * rows[0] - 0.5 * rows[1]], 0.5 * (rows[:-1] + rows[1:]), [1.5 * rows[-1] - 0.5 * rows[-2]]]
    )
    part = np.searchsorted(edges, wave, side="right") - 1
    mean = np.array([intensity[part == i].mean(axis=0, dtype=np.float64) for i in range(rows.size)])
    return rows, mus.astype(np.float64), mean


def write_models(s, folder, planet):
    """Write the three stellar models in the driver's format; return their files by name."""
    direc, star = s["exotic_ld_direc"], (float(s["feh"]), int(float(s["teff"])), float(s["logg"]))
    ours = prefetch_ld.interpolated_model(direc, reduce.LD_GRID, *star)
    models = {"ours": ours, "kurucz": prefetch_ld.interpolated_model(direc, "kurucz", *star)}
    stagger = stagger_model(direc, star, ours[0])
    if stagger is not None:
        models["stagger"] = stagger
    files = {}
    for name, model in models.items():
        files[name] = folder / f"{planet}_{name}.txt"
        prefetch_ld.write_intensity_file(files[name], *model, name)
    return files


def coefficients(model, s, lo, hi):
    """Quadratic coefficients of the bins and of the white light, as Stage 4 makes them."""
    inst, filt = INSTRUMENT[s["mode"]]
    meta = SimpleNamespace(
        exotic_ld_file=None, inst=inst, filter=filt, s4_order=s.get("s4_order"), wave_low=list(lo), wave_hi=list(hi),
        wave_min=lo.min(), wave_max=hi.max(), nspecchan=lo.size, exotic_ld_grid="custom", custom_si_grid=str(model),
        exotic_ld_direc=s["exotic_ld_direc"], minmu=MU_MIN, isplots_S4=0, verbose=False,
    )  # fmt: skip
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    bins = generate_LD.exotic_ld(meta, spec, log)[1]
    meta.nspecchan = 1
    return bins, generate_LD.exotic_ld(meta, spec, log, white=True)[1][0]


def bin_curves(s, topdir, entry):
    """Return the light curve of every bin of one detector with its baseline terms, and the bins' edges and u."""
    with h5py.File(reduce.lc_file(topdir, s["detector"], "sci"), "r") as h:
        t, flux, err = (h[k][()].astype(np.float64) for k in ("time", "data", "err"))  # batman needs native doubles
        mask = h["mask"][()]
        lo, hi, u = h["wave_low"][()], h["wave_hi"][()], h["exotic-ld_quad"][()]
        trace = [h[k][()].astype(np.float64) for k in ("centroid_y", "centroid_sy")] if s["trace_terms"] else []
    _, kept = reduce.removed_ranges(s, topdir, t)
    curves = []
    for i in range(lo.size):
        good = kept & (mask[i] == 0) & np.isfinite(flux[i]) & np.isfinite(err[i]) & (err[i] > 0)
        x = t[good]
        terms = [np.ones(x.size), x - x.mean()]
        terms += [(x >= t[e["first_integration"]]).astype(float) for e in s["tilt_events"]]
        if s["ramp"]:
            terms.append(np.exp(-entry["baseline"]["r1"] * (x - t[np.argmax(kept)])))
        terms += [(c[good] - c[good].mean()) / c[good].std() for c in trace]
        start = (s["period"], entry["t0_bmjd"], entry["rp"])
        curves.append(planet_orbit.WhiteCurve(x, flux[i][good], err[i][good], np.array(terms), u[i], *start))
    return curves, lo.astype(float), hi.astype(float), u


def survey_depths(s, visit, lo):
    """Return the survey's depth and light-curve error of each bin, ppm; NaN where it has none."""
    stem = f"{s['mode']}_{s['detector'].upper()}_R100.csv"
    d = pd.read_csv(reduce.topdir_of(visit) / "spectrum" / stem)
    i = np.abs(d["wave_low"].to_numpy()[:, None] - lo).argmin(axis=0)
    d = d.iloc[i]
    missing = np.abs(d["wave_low"].to_numpy() - lo) > SAME_EDGE_UM
    ppm = d["rp/rs"].to_numpy() ** 2 * PPM
    err = d["rp/rs"].to_numpy() * (d["rp/rs_err_low"] + d["rp/rs_err_hih"]).to_numpy() * PPM
    return np.where(missing, np.nan, ppm), np.where(missing, np.nan, err)


def solve(residuals, x0, steps, bounds=(-np.inf, np.inf)):
    """Least squares with central differences of the given steps: batman's 1e-7 rounding defeats scipy's own steps."""
    steps = np.asarray(steps)

    def derivatives(x):
        return np.column_stack([(residuals(x + e) - residuals(x - e)) / (2 * e.max()) for e in np.diag(steps)])

    fit = least_squares(
        residuals, x0, jac=derivatives, bounds=bounds, x_scale="jac", xtol=1e-10, ftol=1e-12, gtol=1e-12
    )
    if not fit.success:
        raise RuntimeError(f"no convergence: {fit.message}")
    return fit


def depth(curve, u, a, b, t0):
    """Least-squares depth of one light curve on a held orbit, ppm."""
    curve.params.u = [float(x) for x in u]
    return solve(lambda x: curve.residuals(a, b, t0, x[0]), [curve.rp], planet_orbit.DIFF_STEPS[3:]).x[0] ** 2 * PPM


def shared_orbit(curves, setting, white, a_range, start):
    """Fit one orbit to the white light curves with the given coefficients; return it and each detector's mid-time."""
    for k, c in curves.items():
        c.params.u = [float(x) for x in white[k]]
    fit = planet_orbit.fit_shared([curves[k] for k in setting], a_range, start)
    times = dict(zip(setting, fit.t0, strict=True))
    for k in curves:
        if k not in times:
            times[k] = float(planet_orbit.fit_shared([curves[k]], a_range, (fit.a, fit.b), fixed=True).t0[0])
    return fit, times


def fit_strength(curves, setting, white, orbit, a_range):
    """Fit the orbit and one factor a detector on the survey's coefficients to all white light curves together."""
    n = len(setting)

    def residuals(x):
        out = []
        for i, k in enumerate(setting):
            curves[k].params.u = [float(v) * x[2 + 2 * n + i] for v in white[k]]
            out.append(curves[k].residuals(x[0], x[1], curves[k].t0 + x[2 + i], x[2 + n + i]))
        return np.concatenate(out)

    shift = orbit.t0 - np.array([curves[k].t0 for k in setting])
    x0 = np.array([orbit.a, max(orbit.b, planet_orbit.B_START_MIN), *shift, *orbit.rp, *np.ones(n)])
    lo = [
        a_range[0],
        0.0,
        *np.full(n, -planet_orbit.T0_HALF_RANGE),
        *np.full(n, planet_orbit.RP_RANGE[0]),
        *np.zeros(n),
    ]
    hi = [
        a_range[1],
        planet_orbit.B_MAX,
        *np.full(n, planet_orbit.T0_HALF_RANGE),
        *np.full(n, planet_orbit.RP_RANGE[1]),
        *np.full(n, 3.0),
    ]
    da, db, dt, dr = planet_orbit.DIFF_STEPS
    fit = solve(residuals, x0, [da, db, *np.full(n, dt), *np.full(n, dr), *np.full(n, FACTOR_STEP)], (lo, hi))
    x, err = fit.x, np.linalg.norm(np.linalg.pinv(fit.jac), axis=1)
    times = {k: curves[k].t0 + x[2 + i] for i, k in enumerate(setting)}
    return x[0], x[1], times, x[2 + 2 * n :], err[2 + 2 * n :], 2 * fit.cost


def main():  # size-limit-ok: one ordered measurement
    """Measure one planet."""
    planet, folder, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    ld_repairs.repair_ld_bands()
    ld_repairs.repair_ld_integration()
    visits = planet_orbit.visits_of(planet)
    records = {v: json.loads((reduce.topdir_of(v) / "orbit.json").read_text()) for v in visits}
    settings = {(v, d): reduce.load_settings(v, d) for v in visits for d in reduce.detectors(v)}
    curves = {
        k: planet_orbit.load_white(s, reduce.topdir_of(k[0]), records[k[0]]["detectors"][k[1]])
        for k, s in settings.items()
    }
    setting = [k for k, s in settings.items() if not s["fixed_orbit"] and k[1] not in planet_orbit.NOT_SETTING_ORBIT]
    s0 = settings[setting[0]]
    a_range = (s0["a_lo_frac"] * s0["a_rs"], s0["a_hi_frac"] * s0["a_rs"])
    start = (s0["a_rs"], s0["a_rs"] * float(np.cos(np.radians(s0["inc"]))))
    for k in setting:
        planet_orbit.widen_errors(curves[k], a_range, start)

    files = write_models(s0, folder, planet)
    bins = {k: bin_curves(s, reduce.topdir_of(k[0]), records[k[0]]["detectors"][k[1]]) for k, s in settings.items()}
    u = {name: {k: coefficients(f, settings[k], *bins[k][1:3]) for k in settings} for name, f in files.items()}
    for k, (_, _, _, used) in bins.items():
        off = np.abs(u["ours"][k][0] - used).max()
        off_white = np.abs(u["ours"][k][1] - curves[k].params.u).max()
        print(
            f"{k}: coefficients here minus production's at most {off:.1e} in a bin, {off_white:.1e} in the white light"
        )
        if max(off, off_white) > SAME_LD:
            raise ValueError(f"{k}: the survey's limb darkening is not reproduced (limit {SAME_LD})")

    white = {name: {k: u[name][k][1] for k in settings} for name in files}
    fits = {name: shared_orbit(curves, setting, white[name], a_range, start) for name in files}
    ours, times = fits["ours"]
    saved = records[visits[0]]["planet_orbit"]
    if max(abs(ours.a - saved["a_rs"]), abs(ours.b - saved["b"])) > SAME_ORBIT:
        raise ValueError(
            f"{planet}: orbit {ours.a:.4f}, {ours.b:.4f} against the survey's {saved['a_rs']:.4f}, {saved['b']:.4f}"
        )
    # a partly covered transit keeps the mid-time of targets.toml, as in planet_orbit.py
    for name in files:
        fits[name][1].update({k: curves[k].t0 for k, s in settings.items() if s["fixed_orbit"]})
        fit = fits[name][0]
        rise = ", ".join(f"{k[0]} {k[1]} {c - o:+.1f}" for k, c, o in zip(setting, fit.chi2, ours.chi2, strict=True))
        print(
            f"{name}: a/R* {fit.a:.4f} +- {fit.a_err:.4f}, b {fit.b:.4f} +- {fit.b_err:.4f}, "
            f"white chi-square minus ours {fit.chi2.sum() - ours.chi2.sum():+.1f} ({rise})",
            flush=True,
        )

    a_s, b_s, times_s, factor, factor_err, chi2_s = fit_strength(curves, setting, white["ours"], ours, a_range)
    by_visit = {k: f for k, f in zip(setting, factor, strict=True)}
    print(
        f"strength: a/R* {a_s:.4f}, b {b_s:.4f}, white chi-square minus ours {chi2_s - ours.chi2.sum():+.1f}; "
        + ", ".join(f"{k[0]} {k[1]} {f:.3f} +- {e:.3f}" for k, f, e in zip(setting, factor, factor_err, strict=True)),
        flush=True,
    )

    table = []
    for k, (light, lo, hi, used) in bins.items():
        held = (ours.a, ours.b, times[k])
        first = np.array([depth(c, v, *held) for c, v in zip(light, used, strict=True)])
        saved_ppm, error = survey_depths(settings[k], k[0], lo)
        far = np.nanmax(np.abs(first - saved_ppm) / error)
        print(
            f"{k}: repeat minus the survey's depth {np.nanmean(first - saved_ppm):+.1f} ppm on average, scatter "
            f"{np.nanstd(first - saved_ppm):.1f}, at most {far:.2f} of an error",
            flush=True,
        )
        row = {"visit": k[0], "detector": k[1], "lo_um": lo, "hi_um": hi, "survey_ppm": saved_ppm, "ours_ppm": first}
        for name in [n for n in files if n != "ours"]:
            fit, mid = fits[name]
            for label, orbit in ((name, (fit.a, fit.b, mid[k])), (f"{name}_fixed", held)):
                row[label] = np.array([depth(c, v, *orbit) for c, v in zip(light, u[name][k][0], strict=True)]) - first
        # order 2 and a partial transit take the factor of the visit's order 1, or none
        f = by_visit.get(k, by_visit.get((k[0], "order1"), 1.0))
        mid = times_s.get(k, times[k])
        for label, orbit in (("strength", (a_s, b_s, mid)), ("strength_fixed", held)):
            row[label] = (
                np.array([depth(c, np.asarray(v) * f, *orbit) for c, v in zip(light, used, strict=True)]) - first
            )
        table.append(pd.DataFrame(row))
        print(f"{k}: done", flush=True)
    pd.concat(table).round(3).to_csv(out, index=False)
    print(f"{planet}: wrote {out}", flush=True)


if __name__ == "__main__":
    main()
