"""WASP-107b NIRISS, new light curves: the pass bar with limb darkening held (survey) and free (the paper)."""

import json
import sys
from pathlib import Path

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

W = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(W / "code/reduction_pipeline"))
from compare import group_bar  # noqa: E402
from least_squares_fit import fit_channels  # noqa: E402
from reduce import channel_fit, lc_file, load_settings, removed_ranges  # noqa: E402

TOP = W / "data/inhouse_reductions/WASP-107b_SOSS"
orbit = json.loads((TOP / "orbit.json").read_text())
KEYS = {
    "median": "median_abs_resid_sigma",
    "beyond 2": "fraction_beyond_2sigma",
    "error ratio": "median_error_ratio_ours_over_published",
    "slope/err": "slope_over_scaled_err",
    "offset": "offset_ppm",
}


def show(name, fits, det, s):
    """Print the pass bar's numbers for one set of fits."""
    g = group_bar(fits, det, str(W / s["pub_file"]), s["fit_band_um"])
    print(det, name, {k: round(g[v], 3) for k, v in KEYS.items()}, "pass", g["pass"], flush=True)


for det in ("order1", "order2"):
    s = load_settings("WASP-107b_SOSS", det)
    held = fit_channels(s, TOP, "pub", orbit)
    show("limb darkening held", held, det, s)
    with h5py.File(lc_file(TOP, det, "pub"), "r") as h:
        t, F, E, U, M = (np.asarray(h[k][:], float) for k in ("time", "data", "err", "exotic-ld_quad", "mask"))
    kept, o = removed_ranges(s, TOP, t)[1], channel_fit(s, orbit)
    free = held.copy()
    for c in range(len(F)):
        good = kept & (M[c] == 0) & np.isfinite(F[c]) & (E[c] > 0)
        tt, scale = t[good], np.median(F[c][good])
        f, e, x = F[c][good] / scale, E[c][good] / scale, tt - tt.mean()
        q = batman.TransitParams()
        q.t0, q.per, q.a, q.inc = o["time_offset"] + o["t0_rel"], s["period"], o["a_value"], o["inc_value"]
        q.ecc, q.w, q.limb_dark, q.u, q.rp = 0.0, 90.0, "quadratic", list(U[c]), 0.14
        model = batman.TransitModel(q, tt)

        def res(p):  # noqa: D103
            q.rp, q.u = p[0], [2 * np.sqrt(p[3]) * p[4], np.sqrt(p[3]) * (1 - 2 * p[4])]
            return (model.light_curve(q) * (p[1] + p[2] * x) - f) / e

        q12 = np.clip([U[c].sum() ** 2, U[c][0] / (2 * U[c].sum())], 0.02, 0.98)
        r = least_squares(
            res,
            [held.rp[c], 1, 0, *q12],
            bounds=([0, -np.inf, -np.inf, 0, 0], [1, np.inf, np.inf, 1, 1]),
            x_scale="jac",
        )
        free.loc[c, "rp"] = r.x[0]
    show("limb darkening free, survey errors", free, det, s)
