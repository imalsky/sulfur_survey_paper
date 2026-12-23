"""One orbit per planet: a joint fit of the white light curves of all its visits, run between white_fit.py and Stage 5.

usage: planet_orbit.py PLANET

Every visit of targets.toml named PLANET or PLANET_<mode> must have its orbit.json from white_fit.py. The fit shares
a/R* and the impact parameter between all detectors; each detector keeps its own mid-transit time, Rp/R* and baseline
(a line in time, plus its listed flux steps, ramp and trace terms, solved exactly at every step). The ramp rate is held
at the detector's own white-light median. Each curve's errors are scaled by its scatter and by its slow noise
(`slow_noise`), so a curve with slow drifts counts for less. NIRISS order 2, which shares its frames with order 1, and
a visit with `fixed_orbit` take the planet's orbit and do not set it. Rewrites each visit's orbit.json with the shared
orbit, keeps the detector's own fit under `own_fit`, and prints how well the visits agree. Reasons and tests:
extensive_methods.md "Orbit".
"""

import json
import sys
from pathlib import Path
from typing import NamedTuple

import batman
import h5py
import numpy as np
from reduce import detectors, lc_file, load_settings, load_targets, removed_ranges, topdir_of
from scipy.optimize import least_squares
from white_fit import BJD_MINUS_BMJD

MINUTES_PER_DAY = 1440.0
SECONDS_PER_DAY = 86400.0
SLOW_NOISE_MINUTES = (2, 5, 10, 15, 20, 30)  # bin lengths of `slow_noise`
MIN_NOISE_BINS = 8  # fewer bins give no usable scatter
GAP_CADENCES = 1.5  # integrations further apart than this many cadences have a gap between them
T0_HALF_RANGE = 0.02  # days about each detector's own mid-transit time
RP_RANGE = (0.01, 0.4)
B_MAX = 0.99
B_START_MIN = 0.02  # a start at exactly 0 has no slope in b
A_EDGE_FRAC = 0.01  # an a/R* within this fraction of its range from a bound is refused, as in white_fit.py
# Steps of a/R*, b, mid-transit time (days) and Rp/R* in the central differences of the fit: each changes the light
# curve by far more than batman's 1e-7, and by far less than an ingress
DIFF_STEPS = (1e-3, 1e-3, 1e-5, 1e-5)
FIT_TOL = 1e-12
OWN_KEYS = ("t0_bmjd", "t0_bjd_tdb", "a_rs", "inc", "rp")
NOT_SETTING_ORBIT = ("order2",)


class SharedFit(NamedTuple):
    """Best fit of `fit_shared`; t0 (BMJD_TDB days), rp (Rp/R*) and chi2 have one value a curve."""

    a: float
    b: float
    a_err: float
    b_err: float
    t0: np.ndarray
    rp: np.ndarray
    chi2: np.ndarray

    @property
    def inc(self) -> float:
        """Inclination, degrees."""
        return inclination(self.a, self.b)


def inclination(a: float, b: float) -> float:
    """Return the inclination in degrees of a circular orbit."""
    return float(np.degrees(np.arccos(b / a)))


class WhiteCurve:
    """One detector's white light curve, with its baseline solved by linear least squares at every trial transit.

    The baseline terms add up, where Eureka! multiplies the line, ramp and trace terms: the products left out are under
    2 ppm of the flux (extensive_methods.md "Orbit").

    Parameters
    ----------
    t, flux, err : ndarray [n]
        Mid-times (BMJD_TDB days), flux and error, only the integrations that are fitted.
    terms : ndarray [m, n]
        Baseline terms, each multiplied by the transit.
    u : ndarray [2]
        Quadratic limb darkening, held.
    per : float
        Period, days, held.
    t0 : float
        Mid-transit time of the detector's own fit, BMJD_TDB days: the start value.
    rp : float
        Rp/R* of that fit: the start value.
    """

    def __init__(
        self, t: np.ndarray, flux: np.ndarray, err: np.ndarray, terms: np.ndarray, u: np.ndarray, per: float,
        t0: float, rp: float,
    ) -> None:  # fmt: skip
        self.t, self.y, self.w = t, flux / np.median(flux), np.median(flux) / err
        self.terms, self.t0, self.rp = terms, t0, rp
        self.params = q = batman.TransitParams()
        q.t0, q.per, q.a, q.inc, q.ecc, q.w = t0, per, 10.0, 90.0, 0.0, 90.0
        q.rp, q.limb_dark, q.u = rp, "quadratic", [float(x) for x in u]
        self.model = batman.TransitModel(q, t)

    def residuals(self, a: float, b: float, t0: float, rp: float) -> np.ndarray:
        """Return the residuals in units of the errors at a trial transit."""
        q = self.params
        q.a, q.inc, q.t0, q.rp = a, inclination(a, b), t0, rp
        design = (self.model.light_curve(q) * self.terms * self.w).T
        coef = np.linalg.lstsq(design, self.y * self.w, rcond=None)[0]
        return self.y * self.w - design @ coef


def slow_noise(t: np.ndarray, resid: np.ndarray) -> float:
    """Return how much larger the scatter of time-binned residuals is than white noise gives, at least 1.

    It is the median over SLOW_NOISE_MINUTES of the binned scatter times sqrt(points a bin) over the unbinned scatter.
    No bin runs over a gap in the series.
    """
    between = np.diff(t)
    cadence = np.median(between) * MINUTES_PER_DAY
    runs = np.split(resid, np.flatnonzero(between * MINUTES_PER_DAY > GAP_CADENCES * cadence) + 1)
    ratios = []
    for minutes in SLOW_NOISE_MINUTES:
        n = round(minutes / cadence)
        if n < 2:  # a bin of one point
            continue
        means = np.concatenate([r[: len(r) // n * n].reshape(-1, n).mean(axis=1) for r in runs])
        if len(means) >= MIN_NOISE_BINS:
            ratios.append(means.std() * np.sqrt(n) / resid.std())
    if not ratios:
        raise ValueError(f"{len(resid)} integrations of {cadence:.2f} min are too few to measure the slow noise")
    return max(1.0, float(np.median(ratios)))


def fit_shared(
    curves: list[WhiteCurve], a_range: tuple[float, float], start: tuple[float, float], fixed: bool = False
) -> SharedFit:
    """Fit light curves with one a/R* and impact parameter, and a mid-transit time and Rp/R* each.

    Parameters
    ----------
    curves : list of WhiteCurve
        The light curves; their errors `w` must already hold the scatter and slow-noise factors.
    a_range : tuple of float
        Bounds of a/R*.
    start : tuple of float
        Start values of a/R* and the impact parameter.
    fixed : bool
        Hold a/R* and the impact parameter at `start`.

    Returns
    -------
    SharedFit
        The best fit; a_err and b_err are 0 when they are held.
    """
    n = len(curves)
    head = 0 if fixed else 2

    def split(x: np.ndarray) -> tuple[tuple[float, float], np.ndarray, np.ndarray]:
        return (start if fixed else (x[0], x[1])), x[head : head + n], x[head + n :]

    def per_curve(x: np.ndarray) -> list[np.ndarray]:
        (a, b), dt, rp = split(x)
        return [c.residuals(a, b, c.t0 + dt[i], rp[i]) for i, c in enumerate(curves)]

    def derivatives(z: np.ndarray) -> np.ndarray:
        (a, b), dt, rp = split(z * typical)
        jac, first = np.zeros((sum(c.t.size for c in curves), z.size)), 0
        for i, c in enumerate(curves):
            here = np.array([a, b, c.t0 + dt[i], rp[i]])
            columns = [None if fixed else 0, None if fixed else 1, head + i, head + n + i]
            for step, column in zip(np.diag(DIFF_STEPS), columns, strict=True):
                if column is not None:
                    change = c.residuals(*(here + step)) - c.residuals(*(here - step))
                    jac[first : first + c.t.size, column] = change / (2 * step.max()) * typical[column]
            first += c.t.size
        return jac

    x0 = np.array([*([] if fixed else (start[0], max(start[1], B_START_MIN))), *np.zeros(n), *(c.rp for c in curves)])
    lo = np.array([*([] if fixed else (a_range[0], 0.0)), *np.full(n, -T0_HALF_RANGE), *np.full(n, RP_RANGE[0])])
    hi = np.array([*([] if fixed else (a_range[1], B_MAX)), *np.full(n, T0_HALF_RANGE), *np.full(n, RP_RANGE[1])])
    typical = np.array([*([] if fixed else (start[0], 0.1)), *np.full(n, 1e-3), *np.full(n, 0.1)])

    def residuals(z: np.ndarray) -> np.ndarray:
        return np.concatenate(per_curve(z * typical))

    sol = least_squares(
        residuals, x0 / typical, jac=derivatives, bounds=(lo / typical, hi / typical), x_scale="jac",
        xtol=FIT_TOL, ftol=FIT_TOL, gtol=FIT_TOL,
    )  # fmt: skip
    if not sol.success:
        raise RuntimeError(f"the shared-orbit fit did not converge: {sol.message}")
    x = sol.x * typical
    if np.any(np.abs(x[head : head + n]) > 0.99 * T0_HALF_RANGE):
        raise ValueError(f"mid-transit times {x[head : head + n]} days from the detectors' own fits reach the bound")
    (a, b), dt, rp = split(x)
    err = np.linalg.norm(np.linalg.pinv(sol.jac), axis=1) * typical  # square roots of the covariance's diagonal
    a_err, b_err = (0.0, 0.0) if fixed else (float(err[0]), float(err[1]))
    chi2 = np.array([float(r @ r) for r in per_curve(x)])
    return SharedFit(float(a), float(b), a_err, b_err, np.array([c.t0 for c in curves]) + dt, rp, chi2)


def visits_of(planet: str) -> list[str]:
    """Return the targets of targets.toml that are visits of a planet."""
    names = [t for t in load_targets() if t not in ("defaults", "excluded") and t.split("_")[0] == planet]
    if not names:
        raise KeyError(f"no target of planet {planet!r} in targets.toml")
    return sorted(names)


def load_white(s: dict, topdir: Path, entry: dict) -> WhiteCurve:
    """Read one detector's white light curve and build its baseline terms from its settings and its orbit.json entry."""
    det = s["detector"]
    path = Path(lc_file(topdir, det, "sci"))
    if (topdir / "orbit.json").stat().st_mtime < path.stat().st_mtime:  # rewriting orbit.json would hide this
        raise ValueError(f"{topdir / 'orbit.json'} is older than the light curves {path}: rerun white_fit.py")
    with h5py.File(path, "r") as h:
        t, flux, err = (np.asarray(h[k][:], dtype=np.float64) for k in ("time", "flux_white", "err_white"))
        masked = np.asarray(h["mask_white"][:]) != 0
        u = np.asarray(h["exotic-ld_quad_white"][:], dtype=np.float64)[0]
        trace = (
            [np.asarray(h[k][:], dtype=np.float64) for k in ("centroid_y", "centroid_sy")] if s["trace_terms"] else []
        )
    _, kept = removed_ranges(s, topdir, t)
    good = kept & np.logical_not(masked) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    for x in trace:
        good &= np.isfinite(x)
    x = t[good]
    terms = [np.ones(x.size), x - x.mean()]
    terms += [(x >= t[e["first_integration"]]).astype(float) for e in s["tilt_events"]]
    if s["ramp"]:
        terms.append(np.exp(-entry["baseline"]["r1"] * (x - t[np.argmax(kept)])))
    terms += [(c[good] - c[good].mean()) / c[good].std() for c in trace]
    own = entry.get("own_fit", entry)
    return WhiteCurve(x, flux[good], err[good], np.array(terms), u, s["period"], own["t0_bmjd"], own["rp"])


def widen_errors(curve: WhiteCurve, a_range: tuple[float, float], start: tuple[float, float]) -> dict[str, float]:
    """Scale a curve's errors by its scatter and slow noise about its own best orbit; return both and the orbit."""
    own = fit_shared([curve], a_range, start)
    resid = curve.residuals(own.a, own.b, own.t0[0], own.rp[0])
    scatter = float(np.sqrt(own.chi2[0] / (curve.t.size - 4 - len(curve.terms))))
    slow = slow_noise(curve.t, resid)
    curve.w = curve.w / (scatter * slow)
    return {
        "a_rs": own.a,
        "a_err": own.a_err * scatter * slow,
        "b": own.b,
        "b_err": own.b_err * scatter * slow,
        "chi2": float(own.chi2[0]) / (scatter * slow) ** 2,
        "scatter": scatter,
        "slow_noise": slow,
    }


def main() -> None:
    """Fit the planet given as the first command-line argument and rewrite the orbit.json of each of its visits."""
    planet = sys.argv[1]
    visits = visits_of(planet)
    records = {v: json.loads((topdir_of(v) / "orbit.json").read_text()) for v in visits}
    settings = {(v, d): load_settings(v, d) for v in visits for d in detectors(v)}
    periods = {s["period"] for s in settings.values()}
    if len(periods) != 1:
        raise ValueError(f"{planet}: its visits hold different periods {sorted(periods)} in targets.toml; use one")
    curves = {k: load_white(s, topdir_of(k[0]), records[k[0]]["detectors"][k[1]]) for k, s in settings.items()}
    setting = [k for k, s in settings.items() if not s["fixed_orbit"] and k[1] not in NOT_SETTING_ORBIT]
    if not setting:
        raise ValueError(f"{planet}: no detector with a full transit to set the orbit")
    s0 = settings[setting[0]]
    a_range = (s0["a_lo_frac"] * s0["a_rs"], s0["a_hi_frac"] * s0["a_rs"])
    start = (s0["a_rs"], s0["a_rs"] * float(np.cos(np.radians(s0["inc"]))))
    own = {k: widen_errors(curves[k], a_range, start) for k in setting}
    fit = fit_shared([curves[k] for k in setting], a_range, start)
    if min(fit.a - a_range[0], a_range[1] - fit.a) < A_EDGE_FRAC * (a_range[1] - a_range[0]):
        raise ValueError(f"{planet}: the shared a/R* {fit.a:.4f} sits at its bound {a_range}")
    solved = {k: (float(fit.t0[i]), float(fit.rp[i])) for i, k in enumerate(setting)}
    for k, s in settings.items():
        if k in solved:
            continue
        c = curves[k]
        if s["fixed_orbit"]:  # part of a transit: the mid-transit time stays at its targets.toml value
            rp = least_squares(lambda x, c=c: c.residuals(fit.a, fit.b, c.t0, x[0]), [c.rp], bounds=RP_RANGE).x[0]
            solved[k] = (c.t0, float(rp))
        else:
            one = fit_shared([c], a_range, (fit.a, fit.b), fixed=True)
            solved[k] = (float(one.t0[0]), float(one.rp[0]))
    rise = float(fit.chi2.sum() - sum(o["chi2"] for o in own.values()))
    shared = {
        "planet": planet,
        "visits": visits,
        "a_rs": fit.a,
        "a_err": fit.a_err,
        "b": fit.b,
        "b_err": fit.b_err,
        "inc": fit.inc,
        "chi2_rise": rise,
        "chi2_rise_dof": 2 * (len(setting) - 1),
        "set_by": {f"{v} {d}": own[v, d] for v, d in setting},
    }
    for v in visits:
        for d, entry in records[v]["detectors"].items():
            entry.setdefault("own_fit", {k: entry[k] for k in OWN_KEYS})
            t0, rp = solved[v, d]
            entry.update(t0_bmjd=t0, t0_bjd_tdb=t0 + BJD_MINUS_BMJD, a_rs=fit.a, inc=fit.inc, rp=rp)
            was = entry["own_fit"]
            print(
                f"{v} {d}: a/R* {was['a_rs']:.4f} -> {fit.a:.4f}, inclination {was['inc']:.3f} -> {fit.inc:.3f}, "
                f"mid-transit {(t0 - was['t0_bmjd']) * SECONDS_PER_DAY:+.1f} s, depth "
                f"{(rp**2 - was['rp'] ** 2) * 1e6:+.0f} ppm",
                flush=True,
            )
        records[v]["planet_orbit"] = shared
    for v in visits:  # each file is replaced whole, so an interrupted run leaves no half-written orbit
        new = topdir_of(v) / "orbit.json.new"
        new.write_text(json.dumps(records[v], indent=1))
        new.replace(topdir_of(v) / "orbit.json")
    print(
        f"PLANET_ORBIT_DONE {planet}: a/R* {fit.a:.4f} +- {fit.a_err:.4f}, b {fit.b:.4f} +- {fit.b_err:.4f}; one orbit "
        f"raises chi-square by {rise:.1f} for {shared['chi2_rise_dof']} fewer parameters",
        flush=True,
    )


if __name__ == "__main__":
    main()
