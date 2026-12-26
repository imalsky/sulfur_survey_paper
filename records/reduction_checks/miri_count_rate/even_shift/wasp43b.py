"""WASP-43b's transit depth on MIRI against NIRSpec, from public archive products.

usage, from the survey folder: python <this file> > wasp43b.log   (Eureka! python)
One scale height is about 75 ppm of 25,000, so the planet itself makes little difference between the two. One
orbit for both; limb darkening of a like star (WASP-107) times a free strength.
"""

import glob, sys, numpy as np, xarray as xr, batman
from astropy.io import fits
from scipy.optimize import least_squares

W = "/scratch/imalsky/unknowns/w43/"


def miri():
    """Times, light per row and wavelengths of the MIRI visit, extracted from the archive's calibrated images."""
    s = xr.open_dataset(
        sorted(
            glob.glob("data/inhouse_reductions/WASP-107b_MIRI_LRS/mirimage/Stage3*/*/*/S3_*_SpecData.h5")
            + glob.glob("data/inhouse_reductions/WASP-107b_MIRI_LRS/mirimage/Stage3*/*/S3_*_SpecData.h5")
        )[0]
    )
    wv = s.wave_1d.values
    yy = s.x.values if "x" in s.dims else s.y.values
    T, F = [], []
    for f in sorted(glob.glob(W + "*mirimage_calints.fits")):
        with fits.open(f) as h:
            d = h["SCI"].data.astype(float)
            it = h["INT_TIMES"].data
            t = it["int_mid_BJD_TDB"] if "int_mid_BJD_TDB" in it.names else it["int_mid_MJD_UTC"]
            n0 = h[0].header["INTSTART"] - 1
            t = t[n0 : n0 + len(d)] if len(t) > len(d) else t
            bad = h["DQ"].data & 1
        d[bad > 0] = np.nan
        prof = np.nanmedian(d, 0)
        xc = int(np.nanargmax(np.nanmedian(prof[250:390], 0)))
        sky = np.r_[xc - 22 : xc - 11, xc + 12 : xc + 23]
        bg = np.nanmedian(d[:, :, sky], 2)[:, :, None]
        z = d[:, :, xc - 5 : xc + 6] - bg
        med = np.nanmedian(z, 0)
        o = np.where(np.isfinite(z), z, med)
        r = o - med
        sd = 1.4826 * np.nanmedian(abs(r), 0)
        o = np.where(abs(r) > 8 * sd, med, o)
        T.append(t)
        F.append(o.sum(2))
        print(f[-32:], d.shape, "centre column", xc, t[0], t[-1], flush=True)
    F = np.concatenate(F)
    w = np.full(F.shape[1], np.nan)
    i = np.round(yy).astype(int)
    ok = i < len(w)
    w[i[ok]] = wv[ok]
    print("rows", i.min(), i.max(), "wave", np.nanmin(w), np.nanmax(w))
    return np.concatenate(T), F, w


def nrs(det):
    """Times, light per column and wavelengths of one NIRSpec detector, from the archive's extracted spectra."""
    T, F = [], []
    for f in sorted(glob.glob(W + f"*{det}_x1dints.fits")):
        with fits.open(f) as h:
            if not T:
                print(
                    det,
                    [(x.name, x.columns.names[:8] if hasattr(x, "columns") and x.columns else None) for x in h[1:4]],
                    len(h),
                )
            it = h["INT_TIMES"].data
            ex = [x for x in h if x.name == "EXTRACT1D"]
            if len(ex) == 1:
                d = ex[0].data
                fl = d["FLUX"]
                w = d["WAVELENGTH"][0]
                t = d["TDB-MID"] if "TDB-MID" in d.names else None
            else:
                fl = np.array([x.data["FLUX"] for x in ex])
                w = ex[0].data["WAVELENGTH"]
                t = None
            if t is None:
                n0 = h[0].header["INTSTART"] - 1
                t = it["int_mid_BJD_TDB"]
                t = t[n0 : n0 + len(fl)] if len(t) > len(fl) else t
        T.append(np.asarray(t, float))
        F.append(np.asarray(fl, float))
    return np.concatenate(T), np.concatenate(F), w


def fit(tag, t, F, w, lo, hi, ld, orb):
    """Print the white-light depth between two wavelengths with four sets of free parameters."""
    k = (w >= lo) & (w <= hi)
    X = F[:, k]
    X = X / np.nanmedian(X, 0)
    g = np.nanmedian(F[:, k], 0)
    k2 = np.isfinite(g) & (g > 0) & (np.isfinite(X).mean(0) > 0.9)
    X, g = X[:, k2], g[k2]
    sd = 1.4826 * np.nanmedian(abs(np.diff(X, axis=0)), 0)
    g = g * (sd < 5 * np.median(sd))
    y = np.nansum(X * g, 1) / np.nansum(np.isfinite(X) * g, 1)
    y /= np.median(y)
    t = t + (0 if t[0] < 1e5 else -2400000.5)
    P = 0.813474061
    t0 = 55934.292283
    t0 += np.round((np.median(t) - t0) / P) * P
    near = abs(t - t0) < 2.4 / 24
    t, y = t[near], y[near]
    dt = np.median(np.diff(t))
    n = max(1, int(round(60 / (dt * 86400))))
    N = len(t) // n
    T, Y = t[: N * n].reshape(N, n).mean(1), np.median(y[: N * n].reshape(N, n), 1)
    f7 = np.convolve(Y, np.ones(7) / 7, "same")
    s = 1.4826 * np.median(abs(np.diff(Y))) / 2**0.5
    ok = np.ones(N, bool)
    p = batman.TransitParams()
    p.per, p.ecc, p.w, p.limb_dark, p.t0, p.a, p.inc, p.rp, p.u = (
        P,
        0.0,
        90.0,
        "quadratic",
        t0,
        orb[0],
        orb[1],
        0.158,
        list(ld),
    )
    bm = batman.TransitModel(p, T, supersample_factor=5, exp_time=n * dt)
    u = (T - t0) * 24 / 2
    ref = None
    out = []
    for name, fr in (("fixed", []), ("LD strength free", [5]), ("orbit free", [6, 7]), ("all free", [5, 6, 7])):
        on = np.array([0, 1, 2, 3, 4] + fr)
        full = np.array([0.158, 1, 0, 0, 0, 1, 0, 0.0])
        sc = np.array([0.01, 0.001, 0.001, 0.001, 30, 1, 0.02, 0.05])

        def f(z):
            x = full.copy()
            x[on] = full[on] + (z - 1) * sc[on]
            p.rp = x[0]
            p.u = [ld[0] * x[5], ld[1] * x[5]]
            p.t0 = t0 + x[4] / 86400
            p.a = orb[0] * (1 + x[6])
            p.inc = np.degrees(np.arccos((orb[0] * np.cos(np.radians(orb[1])) + x[7]) / p.a))
            return (Y - bm.light_curve(p) * x[1] * (1 + x[2] * u + x[3] * u**2)) / s

        for _ in range(3):
            q = least_squares(lambda z: f(z)[ok], np.ones(len(on)), diff_step=1e-3)
            ok = abs(f(q.x)) < 4.5 * max(1, np.sqrt(2 * q.cost / ok.sum()))
        infl = np.sqrt(2 * q.cost / (ok.sum() - len(on)))
        c = np.sqrt(np.diag(np.linalg.pinv(q.jac.T @ q.jac))) * sc[on] * max(1, infl)
        x = full[on] + (q.x - 1) * sc[on]
        out.append(
            f"{name}: {x[0] ** 2 * 1e6:.0f}+-{2e6 * x[0] * c[0]:.0f} (chi2 {2 * q.cost:.0f}/{ok.sum()})"
            + (f" strength {x[5]:.2f}+-{c[5]:.2f}" if 5 in fr else "")
        )
    print(f"{tag:22s} noise {s * 1e6:.0f} ppm/min | " + " | ".join(out), flush=True)


if __name__ == "__main__":
    M = miri()
    A, B = nrs("nrs1"), nrs("nrs2")
    print("NRS waves", A[2].min(), A[2].max(), B[2].min(), B[2].max(), "times", M[0][[0, -1]], A[0][[0, -1]])
    for orb in ((4.8767, 82.155), (4.859, 82.106)):
        print("orbit a/R* %.4f inc %.3f" % orb)
        for lo, hi in ((2.87, 3.7),):
            fit("NRS1 2.87-3.7", *A, lo, hi, (0.105, 0.208), orb)
        fit("NRS2 3.83-5.15", *B, 3.83, 5.15, (0.092, 0.148), orb)
        for lo, hi, ld in (
            (5, 10, (0.071, 0.104)),
            (5, 6, (0.08, 0.12)),
            (6, 7.5, (0.071, 0.104)),
            (7.5, 10, (0.06, 0.09)),
        ):
            fit(f"MIRI {lo}-{hi}", *M, lo, hi, ld, orb)
