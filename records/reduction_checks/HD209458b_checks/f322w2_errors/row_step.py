"""HD 209458b F322W2: the error ratio against Xue et al. with and without the row-by-row noise step.

The kept light curves of the earlier run (stage3_revision 1, no row step) and of the new run (revision 2) are fitted
with the same code, orbit and trims. The last line frees the two limb-darkening coefficients, as Xue et al.'s stated
fit does.
"""

import json
import sys
from pathlib import Path

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(PAPER / "code/reduction_pipeline"))
from compare import group_bar  # noqa: E402
from least_squares_fit import fit_channels  # noqa: E402
from reduce import channel_fit, lc_file, load_settings, removed_ranges  # noqa: E402

NEW = PAPER / "data/inhouse_reductions/HD209458b_F322W2"
OLD = NEW / "superseded_20261223_200511"
DET = "nrcalong"
TOL = {"xtol": 1e-12, "ftol": 1e-12, "gtol": 1e-12}
s = load_settings("HD209458b_F322W2", DET)


def free_ld_error_factor(top, orbit, ch):
    """Error of Rp/R* with Kipping's q1, q2 free in [0, 1], over the error with the coefficients held."""
    with h5py.File(lc_file(top, DET, "pub"), "r") as h:
        t, f, e, u = (np.asarray(h[k][:], float) for k in ("time", "data", "err", "exotic-ld_quad"))
        m = np.asarray(h["mask"][:]) != 0
    good = removed_ranges(s, top, t)[1] & np.logical_not(m[ch]) & np.isfinite(f[ch]) & (e[ch] > 0)
    t, f, e, u = t[good], f[ch][good], e[ch][good], u[ch]
    scale = np.median(f)
    f, e = f / scale, e / scale
    o = channel_fit(s, orbit)
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc = o["time_offset"] + o["t0_rel"], s["period"], o["a_value"], o["inc_value"]
    q.ecc, q.w, q.rp, q.limb_dark, q.u = 0.0, 90.0, 0.12, "quadratic", list(u)
    model = batman.TransitModel(q, t)
    x = t - t.mean()

    def res(p):
        q.rp = p[0]
        q.u = [2 * np.sqrt(p[3]) * p[4], np.sqrt(p[3]) * (1 - 2 * p[4])] if len(p) > 3 else list(u)
        return (model.light_curve(q) * (p[1] + p[2] * x) - f) / e

    kipping = np.clip([u.sum() ** 2, u[0] / (2 * u.sum())], 0.01, 0.99)
    err = []
    for start, lo, hi in (
        ([0.12, 1, 0], [0, -np.inf, -np.inf], np.inf),
        ([0.12, 1, 0, *kipping], [0, -np.inf, -np.inf, 0, 0], [1, np.inf, np.inf, 1, 1]),
    ):
        r = least_squares(res, start, bounds=(lo, hi), x_scale="jac", **TOL)
        err.append(np.sqrt(np.linalg.inv(r.jac.T @ r.jac)[0, 0] * 2 * r.cost / (t.size - len(start))))
    return err[1] / err[0]


orbits = {"new orbit": json.loads((NEW / "orbit.json").read_text())}
fits = {}
for name, top, orb in (("new light curves", NEW, "new orbit"), ("old light curves", OLD, "new orbit")):
    fits[name, orb] = fit_channels(s, top, "pub", orbits[orb])
    g = group_bar(fits[name, orb], DET, str(PAPER / s["pub_file"]), s["fit_band_um"])
    print(
        f"{name}, {orb}: error ratio {g['median_error_ratio_ours_over_published']:.3f}, scatter over given errors "
        f"{g['median_scatter_mult']:.3f}, median {g['median_abs_resid_sigma']:.2f}, "
        f"slope/err {g['slope_over_scaled_err']:.2f}, offset {g['offset_ppm']:+.1f} ppm, pass {g['pass']}",
        flush=True,
    )
a, b = fits["new light curves", "new orbit"], fits["old light curves", "new orbit"]
r = (a.err_lo / b.err_lo).to_numpy()
print(f"error new/old, per bin: median {np.median(r):.3f}, range {r.min():.3f}-{r.max():.3f}", flush=True)
k = np.array([free_ld_error_factor(NEW, orbits["new orbit"], c) for c in range(len(a))])
print(f"new light curves, free limb darkening: errors x {np.median(k):.3f} ({k.min():.2f}-{k.max():.2f})")
