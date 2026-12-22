"""SPARTA's coded spectroscopic fit (extract_transit_limited.py at 5254ab5), as a maximum-posterior least squares.

What the code does, replicated here (code_post/extract_transit_limited.py, emcee_methods.py:190-235):
  - drop the first EXCL kept integrations (argparse default 1122; get_data_pickle trims rows of the kept array);
  - reject_outliers: 4 sigma clip of data minus a running median (width n/100) and of the errors;
  - y, x positions minus a linear fit in time;
  - model Fstar (1 + A exp(-(t - t_first)/tau) + cy y + cx x + m (t - mean t)) * batman, tau in [0, 0.1] d;
  - Gaussian priors of width 0.1 on u1 and u2 about the tabulated values (centred here on ExoTiC-LD Stagger,
    the model the paper names; the code's limb_dark.txt is not in the repository);
  - no spot mask in the code. Arm "mask" adds Zhang's stated spot phases.
Orbit: Zhang's white-light a/R* and b, our t0 (as score_sparta.py). Fitted: depth, Fstar, A, tau, cy, cx, m, u1, u2.
usage: fit_coded.py PKL TAG [NWORK]   writes sparta_run/coded_<TAG>.csv
"""
import pickle
import sys
from multiprocessing import get_context

import batman
import numpy as np
import pandas as pd
import xarray as xr
from astropy.stats import sigma_clip
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope"
O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
sys.path.insert(0, H)
sys.path.insert(0, O)
from fitlib322 import ORBIT, PER, TIME_OFFSET, load  # noqa: E402
from fit322 import stats  # noqa: E402

A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
INC_Z = float(np.degrees(np.arccos(B_Z / A_Z)))
WIN_Z = (ORBIT["t0"] - 0.000519 * PER, ORBIT["t0"] + 0.00695 * PER)
EXCL = 1122


def fit_one(a):
    t, f, e, y, x, u0, mask = a
    if mask:
        k = (t < WIN_Z[0]) | (t > WIN_Z[1])
        t, f, e, y, x = t[k], f[k], e[k], y[k], x[k]
    det = f - median_filter(f, int(len(f) / 100))
    bad = sigma_clip(det, 4).mask | sigma_clip(e, 4).mask
    k = np.logical_not(bad)
    t, f, e, y, x = t[k], f[k], e[k], y[k], x[k]
    med = np.median(f)
    f, e = f / med, e / med
    dt = t - np.median(t)
    y = y - np.polyval(np.polyfit(dt, y, 1), dt)
    x = x - np.polyval(np.polyfit(dt, x, 1), dt)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = ORBIT["t0"], PER, 0.155, A_Z, INC_Z, 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u0)
    m = batman.TransitModel(p, t)
    d0 = t - t[0]
    tm = t - t.mean()

    def model(v):
        p.rp = np.sqrt(v[0])
        p.u = [v[7], v[8]]
        sysm = v[1] * (1 + v[2] * np.exp(-d0 / v[3]) + v[4] * y + v[5] * x + v[6] * tm)
        return sysm * m.light_curve(p)

    def resid(v):
        r = (f - model(v)) / e
        return np.concatenate([r, [(v[7] - u0[0]) / 0.1, (v[8] - u0[1]) / 0.1]])

    best = None
    for tau0 in (0.005, 0.02, 0.05):
        v0 = [0.0243, 1.0, 0.0, tau0, 0.0, 0.0, 0.0, u0[0], u0[1]]
        lo = [1e-4, 0.5, -1, 1e-5, -1, -1, -1, -2, -2]
        hi = [0.1, 1.5, 1, 0.1, 1, 1, 1, 2, 2]
        r = least_squares(resid, v0, bounds=(lo, hi), x_scale="jac")
        if best is None or r.cost < best.cost:
            best = r
    J = best.jac
    chi2r = np.sum(best.fun[:-2] ** 2) / (len(f) - 9)
    cov = np.linalg.pinv(J.T @ J) * chi2r
    return best.x[0] * 1e6, np.sqrt(cov[0, 0]) * 1e6


def main():
    pkl, tag = sys.argv[1], sys.argv[2]
    nwork = int(sys.argv[3]) if len(sys.argv) > 3 else 14
    base = pd.read_csv(f"{H}/logs/s1_baseline.csv")
    ld = pd.read_csv(f"{H}/logs/s2_ld.csv")
    wlo, whi, sig = base.wave_low.values, base.wave_hi.values, base.sigma_bar.values
    wmid = 0.5 * (wlo + whi)
    u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()
    with open(pkl, "rb") as fh:
        S = pickle.load(fh)
    t = np.asarray(S["times"])[EXCL:] - TIME_OFFSET
    wave = np.asarray(S["wavelengths"])
    data, err = np.asarray(S["data"])[EXCL:], np.asarray(S["errors"])[EXCL:]
    y, x = np.asarray(S["y"])[EXCL:], np.asarray(S["x"])[EXCL:]
    jobs = []
    for ib in range(len(wlo)):
        c = (wave >= wlo[ib]) & (wave < whi[ib])
        f = data[:, c].sum(axis=1)
        e = np.sqrt((err[:, c] ** 2).sum(axis=1))
        for mask in (False, True):
            jobs.append((t, f, e, y, x, u_stag[ib], mask))
    # production light curves through the same fit: same first-integration cut in time, no x (not saved)
    P = load(trim=0, spot_int=None)
    tcut = t[0]
    for ib in range(len(wlo)):
        f = P["flux"][ib]
        k = np.isfinite(f) & (P["t"] >= tcut)
        for mask in (False, True):
            jobs.append((P["t"][k], f[k], P["err"][ib][k], P["ypos"][k], np.zeros(k.sum()),
                         u_stag[ib], mask))
    with get_context("fork").Pool(nwork) as pool:
        res = np.array(pool.map(fit_one, jobs)).reshape(2, len(wlo), 2, 2)
    bins = pd.DataFrame({"wave": wmid, "d_zhang": base.d_pub, "e_zhang": base.e_pub})
    rows = []
    for si, src in enumerate((tag, "production")):
        for mi, arm in enumerate(("nomask", "mask")):
            dd, ee = res[si, :, mi, 0], res[si, :, mi, 1]
            bins[f"d_{src}_{arm}"], bins[f"e_{src}_{arm}"] = dd, ee
            diff = dd - base.d_pub.values
            sl, st = stats(wmid, diff, sig)
            rows.append({"source": src, "arm": arm, "slope": sl, "step": st, "mean": diff.mean(), "rms": diff.std(),
                         "err_ratio": np.median(ee / base.e_pub.values)})
    for arm in ("nomask", "mask"):
        dd = (bins[f"d_{tag}_{arm}"] - bins[f"d_production_{arm}"]).values
        sl, st = stats(wmid, dd, sig)
        rows.append({"source": f"{tag} - production", "arm": arm, "slope": sl, "step": st, "mean": dd.mean(),
                     "rms": dd.std(), "err_ratio": np.nan})
    out = pd.DataFrame(rows)
    out.to_csv(f"{O}/sparta_run/coded_{tag}.csv", index=False)
    bins.to_csv(f"{O}/sparta_run/coded_bins_{tag}.csv", index=False)
    pd.set_option("display.width", 200)
    print(bins.round(1).to_string())
    print(out.round(2).to_string())


if __name__ == "__main__":
    main()
