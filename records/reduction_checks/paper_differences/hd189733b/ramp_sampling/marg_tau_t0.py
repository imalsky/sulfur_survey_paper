"""Posterior-median depths of HD 189733b with the ramp timescale sampled as SPARTA samples it, not at its best fit.

The sampled model is Zhang et al. 2025 eq. 1: F (1 + A exp(-(t - t_first)/tau) + cy y + cx x + m (t - mean t)) * transit,
flat priors on F, A, cy, cx, m, depth and u2, tau uniform in (0, 0.1] d (sparta_run/code_post/emcee_methods.py:200),
u1 fixed (Stagger). The five systematics amplitudes are linear and are integrated exactly; tau and u2 are on grids; depth
is linear about its value at each u2 (a 100 ppm step in 24000). The error scale is integrated with a flat prior.
Arms per bin: "ml" the best fit with tau <= 0.2 (the earlier scores, r1 >= 5 per day), "ml01" with tau <= 0.1,
"marg" the posterior median, "margfix" the same with u1 and u2 both fixed (the coded fit).
Orbit, bins, integrations and tables as score_sparta.py (F322W2) and score444.py (F444W).
usage: marg_tau.py {322|444} [NWORK] [TRIM]
"""
import pickle
import sys
from multiprocessing import get_context

import batman
import numpy as np
import pandas as pd
from scipy.special import gammaln  # noqa: F401  (kept constant term is not needed)

O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks"
A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
INC_Z = float(np.degrees(np.arccos(B_Z / A_Z)))
PER = 2.21857567
TAU = np.concatenate([np.linspace(2e-4, 5e-3, 25), np.linspace(6e-3, 0.1, 48)])
WTAU = np.gradient(TAU)  # uniform prior in tau
TAU_ML = np.concatenate([TAU, np.linspace(0.105, 0.2, 12)])


def solve(t, f, x, y, u, t0, fit_u2, taus):
    """For each (u2, tau): chi2, log|XtX|, conditional depth mean and unscaled variance."""
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = t0, PER, np.sqrt(0.0241), A_Z, INC_Z, 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    m = batman.TransitModel(p, t)
    tl, d0 = t - t.mean(), t - t[0]
    out = []
    u2s = u[1] + np.linspace(-0.12, 0.28, 41) if fit_u2 else np.array([u[1]])
    for u2 in u2s:
        p.u = [u[0], u2]
        dep = 0.0241
        for _ in range(3):  # recentre the depth at the no-ramp optimum
            p.rp = np.sqrt(dep)
            lc = m.light_curve(p)
            p.rp = np.sqrt(dep + 5e-5)
            dl = (m.light_curve(p) - lc) / 5e-5
            X = np.column_stack([lc, lc * tl, lc * x, lc * y, dl])
            c = np.linalg.lstsq(X, f, rcond=None)[0]
            dep += c[4] / c[0]
        base = np.column_stack([lc, lc * tl, lc * x, lc * y, dl * 1e-3])
        for tau in taus:
            X = np.column_stack([base, lc * np.exp(-d0 / tau)])
            N = X.T @ X
            b = X.T @ f
            c = np.linalg.solve(N, b)
            r = f - X @ c
            out.append((u2, tau, r @ r, np.linalg.slogdet(N)[1], dep + 1e-3 * c[4] / c[0],
                        1e-6 * np.linalg.inv(N)[4, 4] / c[0] ** 2))
    return np.array(out)


def post(tab, n, taus, wt):
    """Posterior median and half width of the depth from the grid."""
    npar = 6
    lw = -0.5 * (n - npar - 1) * np.log(tab[:, 2] / tab[:, 2].min()) - 0.5 * tab[:, 3]
    w = np.exp(lw - lw.max()) * np.tile(wt, len(tab) // len(taus))
    w /= w.sum()
    s = np.sqrt(tab[:, 5] * tab[:, 2] / (n - npar))
    g = np.linspace(tab[:, 4].min() - 6 * s.max(), tab[:, 4].max() + 6 * s.max(), 4001)
    from scipy.stats import norm

    cdf = sum(wi * norm.cdf(g, mi, si) for wi, mi, si in zip(w, tab[:, 4], s) if wi > 1e-9)
    q = np.interp([0.16, 0.5, 0.84], cdf, g)
    tm = np.average(tab[:, 1], weights=w)
    edge = w[(tab[:, 0] == tab[:, 0].min()) | (tab[:, 0] == tab[:, 0].max())].sum() if len(np.unique(tab[:, 0])) > 1 else 0
    return q[1] * 1e6, 0.5e6 * (q[2] - q[0]), tm, edge


def one(a):
    t, f, x, y, u, t0 = a
    g = np.isfinite(f)
    t, f, x, y = t[g], f[g] / np.median(f[g]), x[g], y[g]
    x = (x - x.mean()) / (x.std() or 1.0)
    y = (y - y.mean()) / y.std()
    if np.allclose(x, 0):  # no x saved for our production curves
        x = np.random.default_rng(0).standard_normal(len(t))
    n = len(t)
    tm = solve(t, f, x, y, u, t0, True, TAU_ML)
    tf = solve(t, f, x, y, u, t0, False, TAU)
    k = tm[:, 1] <= 0.1 + 1e-9
    ml, ml01 = tm[np.argmin(tm[:, 2])], tm[k][np.argmin(tm[k][:, 2])]
    mg = post(tm[k], n, TAU, WTAU)
    mf = post(tf, n, TAU, WTAU)
    se = lambda r: 1e6 * np.sqrt(r[5] * r[2] / (n - 6))  # noqa: E731
    return [ml[4] * 1e6, se(ml), ml[1], ml01[4] * 1e6, se(ml01), ml01[1], *mg, *mf]


def data322(trim):
    H = f"{R}/f322w2_slope"
    sys.path.insert(0, H)
    import fitlib322 as L

    b = pd.read_csv(f"{H}/logs/s1_baseline.csv")
    ld = pd.read_csv(f"{H}/logs/s2_ld.csv")
    lo, hi = b.wave_low.values, b.wave_hi.values
    win = (L.ORBIT["t0"] - 0.000519 * PER, L.ORBIT["t0"] + 0.00695 * PER)
    P = L.load(trim=trim, spot_int=None)
    return (f"{O}/sparta_run/work/p2/data.pkl", L.TIME_OFFSET, L.ORBIT["t0"], b, lo, hi,
            ld[["u1_stag", "u2_stag"]].to_numpy(), win, P)


def data444(trim):
    F = f"{R}/f444w_slope"
    sys.path.insert(0, F)
    import fitlib as L

    b = pd.read_csv(f"{F}/logs/s1_baseline.csv")
    ld = pd.read_csv(f"{F}/logs/s2_ld.csv")
    w = b.wave.to_numpy()
    P = L.load()
    return (f"{O}/sparta444/work/p2/data.pkl", L.TIME_OFFSET, L.ORBIT["t0"], b, w - 0.025, w + 0.025,
            ld[["u1_stag", "u2_stag"]].to_numpy(), None, P)


def main():
    band = sys.argv[1]
    nwork = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    trim = int(sys.argv[3]) if len(sys.argv) > 3 else (879 if band == "322" else 660)
    path, off, t0, b, lo, hi, u, win, P = (data322 if band == "322" else data444)(trim)
    t0 += float(sys.argv[4]) / 86400.0
    with open(path, "rb") as fh:
        S = pickle.load(fh)
    idx = np.flatnonzero(np.logical_not(S["bad_rows"]))
    t = np.asarray(S["times"]) - off
    k = idx >= trim
    kp = P["t"] >= P["t"][0]
    if win:
        k &= ~((t >= win[0]) & (t <= win[1]))
        kp = ~((P["t"] >= win[0]) & (P["t"] <= win[1]))
    wave, D = np.asarray(S["wavelengths"]), np.asarray(S["data"])
    x, y = np.asarray(S["x"])[k], np.asarray(S["y"])[k]
    jobs = [(t[k], D[k][:, (wave >= a) & (wave < c) & np.any(D != 0, axis=0)].sum(axis=1), x, y, uu, t0)
            for a, c, uu in zip(lo, hi, u)]
    jobs += [(P["t"][kp], P["flux"][i][kp], np.zeros(kp.sum()), P["ypos"][kp], u[i], t0) for i in range(len(lo))]
    with get_context("fork").Pool(nwork) as pool:
        r = np.array(pool.map(one, jobs, chunksize=1)).reshape(2, len(lo), -1)
    wm, sig, dz, ez = 0.5 * (lo + hi), b.sigma_bar.values, b.d_pub.values, b.e_pub.values
    rows = []
    for si, src in enumerate(("sparta", "ours")):
        for name, c in (("ml", 0), ("ml01", 3), ("marg", 6), ("margfix", 10)):
            d, e = r[si, :, c], r[si, :, c + 1]
            q = d - dz
            fit, cov = np.polyfit(wm - wm.mean(), q, 1, w=1 / sig, cov=True)
            rows.append({"curves": src, "fit": name, "slope": fit[0], "slope_err_bins": np.sqrt(cov[0, 0]), "mean": q.mean(),
                         "wmean": np.average(q, weights=1 / sig**2), "rms": q.std(), "err_ratio": np.median(e / ez),
                         "tau_med": np.median(r[si, :, c + 2])})
    out = pd.DataFrame(rows)
    out.to_csv(f"{O}/marg_{band}_trim{trim}_t0{sys.argv[4]}.csv", index=False)
    np.save(f"{O}/marg_{band}_trim{trim}_t0{sys.argv[4]}.npy", r)
    print(band, "trim", trim, "integrations", len(jobs[0][0]), "largest weight at a u2 edge", r[:, :, 9].max())
    print(out.round(3).to_string())


if __name__ == "__main__":
    main()
