"""Two checks of grid_depths.py: is the depth change the same with a free ramp rate, and with each visit's own orbit?

Use: <Eureka! Python> -E -s depth_checks.py MODEL_DIR DEPTHS_DIR      (both as grid_depths.py wrote them)
ramp   Every visit with a ramp: the ramp rate is fitted in every bin instead of held, on the survey's orbit, and the
       change is compared with the `_fixed` columns.
orbit  The NIRCam visits of records/reduction_checks/robustness/nircam: those refits moved each visit's own orbit with
       its limb darkening, where grid_depths.py moves the planet's shared one. Repeated here their way.
"""

import json
import sys
from pathlib import Path

import grid_depths as gd
import numpy as np
import pandas as pd
from grid_depths import ld_repairs, planet_orbit, reduce

EARLIER = gd.PAPER / "records/reduction_checks/robustness/nircam/final"
EARLIER_NAME = {"kurucz": "ld_kurucz_tri", "stagger": "ld_stagger"}
RAMP_STARTS = (30.0, 300.0)  # 1/day, beside the white-light rate: a bin can have two minima
LOG_RATE_STEP = 1e-3
RP_BOUNDS = (0.01, 0.4)


def load(visit, det):
    """Return the settings, the saved orbit, the light curves and the bins of one detector."""
    s, top = reduce.load_settings(visit, det), reduce.topdir_of(visit)
    saved = json.loads((top / "orbit.json").read_text())
    entry = saved["detectors"][det]
    return s, saved["planet_orbit"], entry, gd.bin_curves(s, top, entry)


def free_ramp_depth(curve, u, orbit, rate, column):
    """Least-squares depth of one light curve with its ramp rate free, ppm; the best of three starts."""
    curve.params.u = [float(x) for x in u]
    held = curve.terms.copy()
    elapsed = -np.log(held[column]) / rate  # days since the first kept integration

    def residuals(x):
        curve.terms[column] = np.exp(-np.exp(x[1]) * elapsed)
        return curve.residuals(*orbit, x[0])

    edge = np.log([reduce.RAMP_RATE_MIN, reduce.RAMP_RATE_MAX])
    bounds = ([RP_BOUNDS[0], edge[0] - 2 * LOG_RATE_STEP], [RP_BOUNDS[1], edge[1] + 2 * LOG_RATE_STEP])
    starts = np.clip(np.log([rate, *RAMP_STARTS]), edge[0] + LOG_RATE_STEP, edge[1] - LOG_RATE_STEP)
    steps = [planet_orbit.DIFF_STEPS[3], LOG_RATE_STEP]
    fits = [gd.solve(residuals, [curve.rp, x], steps, bounds) for x in starts]
    curve.terms[:] = held
    return min(fits, key=lambda f: f.cost).x[0] ** 2 * gd.PPM


def check_ramp(planet, models, depths):
    """Print the change of depth with the ramp rate free and held, for each visit of a planet that has a ramp."""
    table = pd.read_csv(depths / f"{planet}.csv")
    for visit in planet_orbit.visits_of(planet):
        for det in reduce.detectors(visit):
            if not reduce.load_settings(visit, det)["ramp"]:
                continue
            s, shared, entry, (light, lo, hi, u) = load(visit, det)
            orbit = (shared["a_rs"], shared["b"], entry["t0_bmjd"])
            column = 2 + len(s["tilt_events"])
            rows = table[(table.visit == visit) & (table.detector == det)]

            def fit(coefficients, light=light, orbit=orbit, rate=entry["baseline"]["r1"], column=column):
                pairs = zip(light, coefficients, strict=True)
                return np.array([free_ramp_depth(c, v, orbit, rate, column) for c, v in pairs])

            first = fit(u)
            for grid in [g for g in EARLIER_NAME if g in rows]:
                free = fit(gd.coefficients(models / f"{planet}_{grid}.txt", s, lo, hi)[0]) - first
                held = rows[f"{grid}_fixed"].to_numpy()
                print(
                    f"ramp  {visit} {grid}: change with the rate held {held.mean():+.1f} ppm, free {free.mean():+.1f}; "
                    f"free minus held: median {np.median(free - held):+.1f}, scatter {np.std(free - held):.1f}, "
                    f"largest {np.abs(free - held).max():.1f}",
                    flush=True,
                )


def check_orbit(planet, visit, models):
    """Print the change of depth when each visit's own orbit moves with the limb darkening, and the earlier one."""
    s, _, entry, (light, lo, hi, u) = load(visit, "nrcalong")
    white = planet_orbit.load_white(s, reduce.topdir_of(visit), entry)
    a_range = (s["a_lo_frac"] * s["a_rs"], s["a_hi_frac"] * s["a_rs"])
    start = (s["a_rs"], s["a_rs"] * float(np.cos(np.radians(s["inc"]))))
    first = planet_orbit.fit_shared([white], a_range, start)
    earlier = pd.read_csv(EARLIER / f"{visit}_delta_retrievalbins.csv")
    for grid, name in EARLIER_NAME.items():
        old = earlier[earlier.alternative == name]
        if old.empty:
            continue
        near = np.abs((lo + hi)[:, None] / 2 - old.wavelength_um.to_numpy()).argmin(axis=0)
        bins, white_u = gd.coefficients(models / f"{planet}_{grid}.txt", s, lo, hi)
        white.params.u = [float(x) for x in white_u]
        moved = planet_orbit.fit_shared([white], a_range, start)
        new = np.array(
            [
                gd.depth(light[i], bins[i], moved.a, moved.b, moved.t0[0])
                - gd.depth(light[i], u[i], first.a, first.b, first.t0[0])
                for i in near
            ]
        )
        print(
            f"orbit {visit} {grid}: change with the visit's own orbit {new.mean():+.1f} ppm, earlier "
            f"{old.delta_ppm.mean():+.1f}, scatter of the difference {np.std(new - old.delta_ppm.to_numpy()):.1f}",
            flush=True,
        )


if __name__ == "__main__":
    model_dir, depth_dir = Path(sys.argv[1]), Path(sys.argv[2])
    ld_repairs.repair_ld_bands()
    ld_repairs.repair_ld_integration()
    for name in ("WASP-39b", "WASP-80b", "WASP-107b", "HD209458b", "HAT-P-12b", "HD189733b"):
        check_ramp(name, model_dir, depth_dir)
    for name, one_visit in (
        ("WASP-80b", "WASP-80b_F322W2"),
        ("WASP-80b", "WASP-80b_F444W"),
        ("WASP-39b", "WASP-39b_F322W2"),
        ("HD209458b", "HD209458b_F322W2"),
        ("WASP-107b", "WASP-107b_F322W2"),
    ):
        check_orbit(name, one_visit, model_dir)
