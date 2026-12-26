"""HAT-P-12b's MIRI depth against the form of the term for the start of the visit.

usage: python hatp12b_start_term.py > hatp12b_start_term.log   (Eureka! python)
Least squares on the Stage 4 light curves with the survey's orbit and limb darkening; trace position and width are
in every fit. Printed: depth and error (ppm, red noise over 10 min included) and, in brackets, the BIC over the best.
"""

import batman, numpy as np
from free_limb_darkening import R, load
from scipy.optimize import minimize

VISIT, RP = "HAT-P-12b", 0.1366
CUTS = (0.05, 0.33, 0.7, 1.0, 1.5)  # hours dropped at the start; the spectra drop 0.5
BANDS = ((5, 9.9), (5, 5.6), (5.6, 6.7), (6.7, 8.3), (8.3, 9.9))  # um
# Starting values of the nonlinear parameters: ln of a rate per day, or of a time in hours for log and hyperbola.
FORMS = {
    "exp+line": [[2.0], [3.0], [4.0]],
    "exp": [[1.0], [2.0], [3.0]],
    "2exp+line": [[2.0, 5.0], [3.0, 4.5]],
    "log+line": [[-2.0], [0.0]],
    "hyperbola+line": [[-1.0], [1.0]],
    "quadratic": [[]],
    "cubic": [[]],
    "line": [[]],
}

lc, epf, clip, _ = load(R + VISIT + "_MIRI_LRS/mirimage")
t = lc.time.values.astype(float)
u = t - t[0]
wave = lc.wavelength.values
name = next(q for q in lc if "exotic-ld_quad" in q and "white" not in q)
flux = lc.data.values.astype(float)
flux[lc.mask.values.astype(bool)] = np.nan
median = np.nanmedian(flux, 1, keepdims=True)
weight = (median / np.nanmedian(lc.err.values.astype(float), 1, keepdims=True))[:, 0] ** 2
good = np.isfinite(median[:, 0]) & np.isfinite(weight) & np.isfinite(lc[name].values).all(1)
trace = [lc[k].values.astype(float) for k in ("centroid_y", "centroid_sy")]
trace = [(q - np.nanmedian(q)) / np.nanstd(q) for q in trace]


def transit(rp, ld):
    """Transit light curve with the survey's orbit."""
    p = batman.TransitParams()
    p.per, p.ecc, p.w, p.limb_dark, p.inc, p.rp, p.u = epf["per"], 0.0, 90.0, "quadratic", epf["inc"], rp, list(ld)
    p.a = epf["a"] if "a" in epf else epf["ars"]
    t0 = epf["t0"] + (epf.get("time_offset", 0) or 0)
    p.t0 = t0 + np.round((np.median(t) - t0) / p.per) * p.per
    return batman.TransitModel(p, t, supersample_factor=3, exp_time=np.median(np.diff(t))).light_curve(p)


def baseline(form, z):
    """Baseline terms of one form."""
    x = (u - u.mean()) / np.ptp(u)
    out = [np.ones_like(u)]
    out += [x] if "line" in form or form in ("quadratic", "cubic") else []
    out += [x**2] if form in ("quadratic", "cubic") else []
    out += [x**3] if form == "cubic" else []
    out += [np.exp(-np.exp(q) * u) for q in z] if "exp" in form else []
    out += [np.log(24 * u + np.exp(z[0]))] if "log" in form else []
    out += [1 / (24 * u + np.exp(z[0]))] if "hyperbola" in form else []
    return out + trace


def fit(y, ld, cut, form):
    """Depth, error (ppm) and BIC of one light curve."""
    f0 = transit(RP, ld)
    slope = (transit(RP + 1e-4, ld) - f0) / 1e-4
    keep = np.isfinite(y) & (24 * u >= cut)
    noise = 1.4826 * np.median(abs(np.diff(y[keep]))) / 2**0.5

    def solve(z):
        """Linear solution at given nonlinear parameters: design, coefficients, residuals."""
        D = np.vstack([np.array(baseline(form, z)) * f0, slope])[:, keep].T
        c = np.linalg.lstsq(D, y[keep], rcond=None)[0]
        return D, c, y[keep] - D @ c

    def cost(z):
        """Chi-square with a wall far outside the useful rates."""
        return (solve(z)[2] ** 2).sum() / noise**2 + 1e3 * np.sum(np.clip(abs(np.array(z) - 2) - 5, 0, None) ** 2)

    for _ in range(2):
        tries = [minimize(cost, z, method="Nelder-Mead").x if z else [] for z in FORMS[form]]
        D, c, e = solve(min(tries, key=cost))
        bad = abs(e) > 5 * noise
        if not bad.any():
            break
        keep[np.flatnonzero(keep)[bad]] = False
    n = 15  # integrations in 10 min
    m = len(e) // n
    red = max(1, e[: m * n].reshape(m, n).mean(1).std() * n**0.5 / e.std())
    rp = RP + c[-1] / c[0]
    err = (np.linalg.pinv(D.T @ D)[-1, -1] * e.var()) ** 0.5 / c[0]
    size = len(c) + len(FORMS[form][0])
    return rp**2 * 1e6, 2e6 * rp * err * red, (e**2).sum() / noise**2 + size * np.log(len(e))


if __name__ == "__main__":
    for lo, hi in BANDS:
        k = good & (wave >= lo) & (wave < hi)
        x, w = flux[k] / median[k], weight[k]
        ok = np.isfinite(x)
        y = np.nansum(np.where(ok, x, 0) * w[:, None], 0) / np.sum(ok * w[:, None], 0)
        ld = (lc[name].values[k] * w[:, None]).sum(0) / w.sum()
        for cut in CUTS:
            r = {f: fit(y, ld, cut, f) for f in FORMS}
            best = min(q[2] for q in r.values())
            row = "; ".join(f"{f} {q[0]:.0f}+-{q[1]:.0f} [{q[2] - best:.0f}]" for f, q in r.items())
            print(f"{lo}-{hi} um, cut {cut} h: {row}", flush=True)
