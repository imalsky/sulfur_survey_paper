"""Alternative orbits for the SOSS robustness study: white-light least squares (own, literature, joint, posterior +-1 sigma)."""
import glob

import batman
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import rb


def _white_data(v):
    g = np.isfinite(v["fw"]) & np.isfinite(v["ew"]) & (v["ew"] > 0) & ~v["mw"] & ~v["removed"]
    f, e = v["fw"][g], v["ew"][g]
    med = np.median(f)
    return v["time"][g], f / med, e / med, g


def white_fit(vs, free=("t0", "a", "inc"), start=None, fixed=None, steps=True):
    """Least-squares white-light fit of one or two orders (shared free orbit parameters); returns orbit dict.

    vs: list of visit dicts (orders of one visit). start: orbit dict to start from (default production of vs[0]).
    fixed: dict of orbit values held (not in free). Bounds follow the driver's white fit: a in [0.6, 1.4] x start, inc <= 90.
    """
    start = dict(vs[0]["orbit"]) if start is None else dict(start)
    if fixed:
        start.update(fixed)
    data = [_white_data(v) for v in vs]
    models = []
    for v, (t, f, e, g) in zip(vs, data):
        q = batman.TransitParams()
        q.t0, q.per, q.a, q.inc, q.ecc, q.w = start["t0"], start["per"], start["a"], start["inc"], 0.0, 90.0
        q.rp, q.limb_dark, q.u = 0.1, "quadratic", list(v["ldw"][0]) if v["ldw"].ndim > 1 else list(v["ldw"])
        models.append((q, batman.TransitModel(q, t)))
    names = list(free)
    x0 = [start[n] for n in names]
    lb = [start["t0"] - 0.05 if n == "t0" else (0.6 * start["a"] if n == "a" else 75.0) for n in names]
    ub = [start["t0"] + 0.05 if n == "t0" else (1.4 * start["a"] if n == "a" else 90.0) for n in names]
    per_order = []
    for k, v in enumerate(vs):
        x0 += [0.12, 1.0, 0.0] + [0.0] * len(v["steps_t"])
        lb += [0.0, 0.5, -1.0] + [-0.1] * len(v["steps_t"])
        ub += [0.5, 1.5, 1.0] + [0.1] * len(v["steps_t"])
        per_order.append(3 + len(v["steps_t"]))
    ns = len(names)

    def resid(x, scale=None):
        orb = dict(start)
        for n, val in zip(names, x[:ns]):
            orb[n] = val
        out = []
        pos = ns
        for k, (v, (t, f, e, g)) in enumerate(zip(vs, data)):
            q, m = models[k]
            q.t0, q.a, q.inc = orb["t0"], orb["a"], orb["inc"]
            q.rp = x[pos]
            lc = m.light_curve(q) * (x[pos + 1] + x[pos + 2] * (t - t.mean()))
            for j, ts in enumerate(v["steps_t"]):
                lc = lc * (1.0 + x[pos + 3 + j] * (t >= ts))
            out.append((lc - f) / e)
            pos += per_order[k]
        return np.concatenate(out)

    sol = least_squares(resid, x0, bounds=(lb, ub), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=3000)
    orb = dict(start)
    for n, val in zip(names, sol.x[:ns]):
        orb[n] = float(val)
    orb["rp_white"] = [float(sol.x[ns + sum(per_order[:k])]) for k in range(len(vs))]
    return orb


def posterior_b_orbits(v, q=0.16):
    """Orbits at the 16th and 84th percentile of b = a cos(i) of the production white-light chain (slice medians)."""
    f = glob.glob(str(rb.PROD / v["target"] / v["order"] / "Stage5_white/S5_*/ap*/S5_emcee_samples_white.h5"))
    assert len(f) == 1
    with h5py.File(f[0]) as h:
        t0, a, inc = (h[k][()] for k in ("t0", "a", "inc"))
    toff = v["orbit_json"]["time_offset"]
    b = a * np.cos(np.radians(inc))
    out = {}
    for tag, qq in (("bm", q), ("bp", 1 - q)):
        lo, hi = np.quantile(b, [max(0, qq - 0.03), min(1, qq + 0.03)])
        s = (b >= lo) & (b <= hi)
        o = dict(v["orbit"])
        o["t0"], o["a"], o["inc"] = float(np.median(t0[s]) + toff), float(np.median(a[s])), float(np.median(inc[s]))
        out[tag] = o
    out["b_med"] = float(np.median(b))
    out["b_16_84"] = [float(x) for x in np.quantile(b, [0.16, 0.84])]
    return out


def literature(name):
    """a/R*, inc (deg) from records/planet_parameters/reduction_params.csv (the NASA archive composite the survey lists)."""
    p = pd.read_csv(rb.PAPER / "records/planet_parameters/reduction_params.csv")
    p["key"] = p["pl_name"].str.replace(" ", "")
    r = p[p["key"] == name].iloc[0]
    return float(r["pl_ratdor"]), float(r["pl_orbincl"])
