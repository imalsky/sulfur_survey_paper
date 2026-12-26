"""MIRI's transit depth from plain sums minus the depth from optimal extraction, and what is left of its step.

usage: python plain_or_optimal.py > plain_or_optimal.log   (Eureka! python)
The ratio of the two light curves of a bin is fitted with the transit shape and the baseline terms of Stage 5, so
the star's own noise cancels. Both spectra are in the same Stage 3 file.
"""

import csv, glob, json, os
import batman, h5py, numpy as np
from free_limb_darkening import R, load

VISITS = ("HD209458b", "WASP-80b", "WASP-107b", "WASP-39b", "HAT-P-12b")
BANDS = np.array([5, 5.5, 6, 7, 8.5, 10.01])  # um


def table(path):
    """Columns of a spectrum file as arrays."""
    rows = list(csv.DictReader(open(path)))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k}


def step(visit):
    """MIRI's mean depth at 5-5.5 um minus the near infrared's at 4.7-5 um, and its error, ppm.

    Adopted spectra. NIRCam F444W where the planet has it, otherwise NIRSpec.
    """
    files = glob.glob(R + visit + "*/spectrum/*_R100.csv")
    near = [f for f in files if "F444W" in f] or [f for f in files if "NRS" in f]
    mean = []
    for use, lo, hi in (([f for f in files if "MIRI" in f], 5, 5.5), (near, 4.7, 5)):
        d, e = [], []
        for f in use:
            c = table(f)
            k = (c["wave"] >= lo) & (c["wave"] < hi)
            d += list(1e6 * c["rp/rs"][k] ** 2)
            e += list(1e6 * (c["rp/rs"] * (c["rp/rs_err_low"] + c["rp/rs_err_hih"]))[k])
        w = np.array(e) ** -2
        mean.append((np.average(d, weights=w), 1 / w.sum()))
    return mean[0][0] - mean[1][0], (mean[0][1] + mean[1][1]) ** 0.5


def ratio_depths(top):
    """Bin centres, plain minus optimal depth, its error and the bin errors, all in ppm."""
    lc, epf, clip, _ = load(top)
    s3 = max(glob.glob(top + "/Stage3/S3_*"), key=os.path.getmtime)
    masked = json.load(open(glob.glob(s3 + "/*COMPLETE*")[0]))["masked_columns"]
    with h5py.File(glob.glob(s3 + "/*/S3_*_SpecData.h5")[0]) as h:
        wave, x, t = (h[k][:].astype(float) for k in ("wave_1d", "x", "time"))
        opt, plain = (np.squeeze(h[k][:]).astype(float) for k in ("optspec", "stdspec"))
        bad = np.squeeze(h["optmask"][:]) != 0
    keep = np.ones(len(t), bool)
    for a, b in clip:
        keep[a:b] = False
    spec = table(glob.glob(top.rsplit("/", 1)[0] + "/spectrum/MIRI_LRS_MIRIMAGE_R100.csv")[0])
    name = next(q for q in lc if "exotic-ld_quad" in q and "white" not in q)
    ld, lw = lc[name].values, lc.wavelength.values
    p = batman.TransitParams()
    p.per, p.ecc, p.w, p.limb_dark, p.inc = epf["per"], 0.0, 90.0, "quadratic", epf["inc"]
    p.a = epf["a"] if "a" in epf else epf["ars"]
    t0 = epf["t0"] + (epf.get("time_offset", 0) or 0)
    p.t0 = t0 + np.round((np.median(t) - t0) / p.per) * p.per
    u = t - t[0]
    with h5py.File(glob.glob(s3 + "/*/S3_*_SpecData.h5")[0]) as h:
        pos = [np.squeeze(h[k][:]).astype(float) for k in ("centroid_y", "centroid_sy") if k in h]
    base = [np.ones_like(u), u, np.exp(-20 * u), np.exp(-60 * u)] + [
        np.where(np.isfinite(q), q, np.nanmedian(q)) for q in pos
    ]
    out = []
    for lo, hi, rp in zip(spec["wave_low"], spec["wave_hig"], spec["rp/rs"]):
        s = np.flatnonzero((wave >= lo) & (wave < hi) & np.logical_not(np.isin(x, masked)))
        p.rp, p.u = rp, list(np.nanmean(ld[(lw >= lo) & (lw < hi)], 0))
        shape = 1 - batman.TransitModel(p, t).light_curve(p)
        ok = np.isfinite(opt[:, s]) & np.isfinite(plain[:, s]) & np.logical_not(bad[:, s])
        mo, mp = (np.nanmedian(np.where(ok, q[:, s], np.nan), 0) for q in (opt, plain))
        y = np.log(np.nansum(np.where(ok, plain[:, s] / mp * mo, 0), 1) / np.nansum(np.where(ok, opt[:, s], 0), 1))
        X = np.array([(b - b.mean()) / b.std() if b.std() else b for b in base] + [-shape / rp**2]).T
        use = keep & np.isfinite(y)
        for _ in range(4):
            c = np.linalg.lstsq(X[use], y[use], rcond=None)[0]
            e = y - X @ c
            use = keep & np.isfinite(y) & (abs(e) < 5 * 1.4826 * np.nanmedian(abs(e[use])))
        cov = np.linalg.pinv(X[use].T @ X[use]) * e[use].var()
        err = rp * (spec["rp/rs_err_low"] + spec["rp/rs_err_hih"])[spec["wave_low"] == lo][0]
        out.append((c[-1] * (1 - rp**2) * 1e6, cov[-1, -1] ** 0.5 * 1e6, err * 1e6))
    return spec["wave"], np.array(out).T


def shift_size(change, errors, shared):
    """Size of a change in units of the fit's noise, a free offset taken out.

    It is the most the change can move any one parameter, in its widths.
    """
    k = np.linalg.inv(np.diag(errors**2) + sum(np.outer(a, a) for a in shared))
    one = np.ones(len(change))
    k -= np.outer(k @ one, k @ one) / (one @ k @ one)
    return (change @ k @ change) ** 0.5


if __name__ == "__main__":
    left = []
    for v in VISITS:
        top = glob.glob(R + v + "_MIRI*/mirimage")[0]
        w, (d, e, s) = ratio_depths(top)
        sets = [(w >= a) & (w < b) for a, b in zip(BANDS[:-1], BANDS[1:])]
        mean = [(np.average(d[q], weights=e[q] ** -2), (e[q] ** -2).sum() ** -0.5) for q in sets]
        law = np.polyval(np.polyfit(w - 7, d, 2, w=1 / np.hypot(e, 8)), w - 7)
        c = table(glob.glob(R + v + "_MIRI*/spectrum/*shared_err.csv")[0])
        shared = [2e6 * c["rp/rs"] * c[k] for k in ("rp/rs_after_reset", "rp/rs_count_rate")]
        depth = 1e6 * np.mean(c["rp/rs"] ** 2)
        blue = sum(np.average(a[sets[0]], weights=s[sets[0]] ** -2) for a in shared)
        gap, gap_err = step(v)
        rest = gap + blue + mean[0][0]
        left.append((gap, blue, mean[0][0], rest, gap_err))
        print(
            f"{v}: plain minus optimal, ppm: "
            + "; ".join(f"{a:.1f}-{b:.1f} um {m:+.0f}+-{q:.0f}" for a, b, (m, q) in zip(BANDS[:-1], BANDS[1:], mean))
            + f" ({100 * mean[0][0] / depth:.2f} % of the depth at the blue end)"
            " | size against the noise, smooth curve:"
            f" {shift_size(law, s, []):.2f}, with the two shared count errors {shift_size(law, s, shared):.2f}"
            f" | step {gap:.0f}+-{gap_err:.0f}, count effects {blue:.0f}, extraction {mean[0][0]:.0f}, left {rest:+.0f}"
        )
    q = np.array(left).T
    wt = q[4] ** -2
    m = np.average(q[3], weights=wt)
    print(
        f"all five: step {np.average(q[0], weights=wt):.0f}, count effects {np.average(q[1], weights=wt):.0f},"
        f" extraction {np.average(q[2], weights=wt):.0f}, left {m:+.0f}+-{wt.sum() ** -0.5:.0f},"
        f" chi2 {((q[3] - m) ** 2 * wt).sum():.1f} for 4"
    )
