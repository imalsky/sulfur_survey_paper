"""The second MIRI transit of HAT-P-12b, in the slit (program 6219, 2025-03-27), against the survey's slitless one.

usage: python hatp12b_slit.py > hatp12b_slit.log   (Eureka! python)
Row sums cut from the public count-rate images (saved outside git), with the survey's orbit and limb darkening. The
sky is taken from the slit's side columns, from a blank exposure, or left in; the box is 9 or 5 pixels.
Printed: depth and error (ppm, red noise over 9 min included); for the 0.4 h cut the BIC over the best form in brackets.
"""

import csv, glob
import batman, numpy as np
from hatp12b_start_term import R, epf, good, lc, name, wave
from scipy.ndimage import median_filter
from scipy.optimize import minimize

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/"
T0, EXPOSURE = 59986.92559784586, 27.75 / 86400  # mid-transit of the survey's orbit (BMJD_TDB); integration, days
BANDS = ((4.7, 5.0), (5, 5.6), (5.6, 6.7), (6.7, 8.3), (8.3, 9.9), (5, 9.9))  # um
CUTS, FORMS = (0.4, 1.5, 2.5), ("exp+line", "quadratic", "line")
s = {k: v for k, v in np.load(W + "slit_img.npz").items()}
blank = np.load(W + "slit_blank_on.npy")
t = s["t"].astype(float)
u = t - t[0]
x = (u - u.mean()) / np.ptp(u)
trace = [(q - q.mean()) / q.std() for q in (s["pos"], s["wid"])]


def light(lo, hi, box, sky):
    """Weighted light curve of a band."""
    level = {"side columns": np.nanmedian(s["sky"], 0), "blank exposure": blank, "left in": 0 * blank}[sky]
    k = (s["wave"] >= lo) & (s["wave"] < hi)
    f = (s["f" + box] - level * s["n" + box])[:, k]
    f = f / np.nanmedian(f, 0)
    f = f[:, np.isfinite(f).any(0)]
    noise = 1.4826 * np.nanmedian(abs(np.diff(f, axis=0)), 0) / 2**0.5
    smooth = median_filter(np.nan_to_num(f, nan=1.0), size=(21, 1))
    f = np.where(abs(f - smooth) < 5.5 * noise, f, smooth)
    return (f / noise**2).sum(1) / (1 / noise**2).sum()


def fit(y, lo, hi, cut, form, shift):
    """Depth, error (ppm) and BIC, mid-transit moved by ``shift`` seconds."""
    k = good & (wave >= max(lo, 5)) & (wave < max(hi, 5.3))
    p = batman.TransitParams()
    p.per, p.ecc, p.w, p.limb_dark, p.a, p.inc = epf["per"], 0.0, 90.0, "quadratic", 11.7083, 88.91827
    p.t0 = T0 + np.round((np.median(t) - T0) / p.per) * p.per + shift / 86400
    p.rp, p.u = 0.1366, list(lc[name].values[k].mean(0))
    m = batman.TransitModel(p, t, supersample_factor=3, exp_time=EXPOSURE)
    f0 = m.light_curve(p)
    p.rp += 1e-4
    slope = (m.light_curve(p) - f0) / 1e-4
    keep = 24 * u >= cut

    def solve(z):
        """Linear solution at one ln rate of the exponential."""
        b = [np.ones_like(u), x, *trace] + ([x**2] if form == "quadratic" else [])
        b += [np.exp(-np.exp(z[0]) * u)] if form == "exp+line" else []
        D = np.vstack([np.array(b) * f0, slope])[:, keep].T
        c = np.linalg.lstsq(D, y[keep], rcond=None)[0]
        return D, c, y[keep] - D @ c

    def cost(z):
        """Residuals, the rate held at 1 to 5 in ln per day."""
        return (solve(z)[2] ** 2).sum() * 1e8 + 1e3 * max(0, abs(z[0] - 3) - 2) ** 2

    z = (
        min((minimize(cost, [q], method="Nelder-Mead") for q in (2.0, 3.5)), key=lambda g: g.fun).x
        if "exp" in form
        else None
    )
    D, c, e = solve(z)
    n = 20  # integrations in 9 min
    j = len(e) // n
    red = max(1, e[: j * n].reshape(j, n).mean(1).std() * n**0.5 / e.std())
    rp = 0.1366 + c[-1] / c[0]
    err = (np.linalg.pinv(D.T @ D)[-1, -1] * e.var()) ** 0.5 / c[0]
    return rp**2 * 1e6, 2e6 * rp * err * red, len(e) * np.log((e**2).mean()) + D.shape[1] * np.log(len(e))


if __name__ == "__main__":
    y = light(5, 9.9, "4.5", "side columns")
    shift = min(np.arange(-60, 61, 10), key=lambda q: fit(y, 5, 9.9, 0.7, "exp+line", q)[2])
    print("mid-transit against the survey's orbit, s:", shift)
    for lo, hi in BANDS:
        own = []
        for f in glob.glob(R + "HAT-P-12b/spectrum/*_R100.csv") + glob.glob(R + "HAT-P-12b_MIRI*/spectrum/*_R100.csv"):
            q = [r for r in csv.DictReader(open(f)) if lo <= float(r["wave"]) < hi]
            if q:
                rp = np.array([float(r["rp/rs"]) for r in q])
                w = (rp * np.array([float(r["rp/rs_err_low"]) + float(r["rp/rs_err_hih"]) for r in q])) ** -2
                d = 1e6 * np.average(rp**2, weights=w)
                own.append(f"{f.split('/')[-1].split('_')[0]} {d:.0f}+-{1e6 * w.sum() ** -0.5:.0f}")
        print(f"{lo}-{hi} um, the survey's spectra: " + ", ".join(own))
        for box, sky in (
            ("4.5", "side columns"),
            ("2.5", "side columns"),
            ("4.5", "blank exposure"),
            ("4.5", "left in"),
        ):
            y = light(lo, hi, box, sky)
            r = {(f, c): fit(y, lo, hi, c, f, shift) for f in FORMS for c in CUTS}
            best = min(r[f, CUTS[0]][2] for f in FORMS)
            row = [
                f"{f}, cut {c} h {q[0]:.0f}+-{q[1]:.0f}" + (f" [{q[2] - best:.0f}]" if c == CUTS[0] else "")
                for (f, c), q in r.items()
            ]
            print(f"   slit, box {2 * float(box):.0f}, sky {sky}: " + "; ".join(row), flush=True)
