"""Why does the real F322W2 spectrum scatter more than its matrix says? Fake dips, halves, limb darkening, the model."""
import copy

import numpy as np
import pandas as pd
from scipy.stats import chi2 as X2

import lib
from coverage import SLOW_MIN

SN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise"
RUN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks/runs/hd189733b_all_nautilus/"
PPM = 1e6
sp, ro, ob = np.load(RUN + "spectra.npz"), np.load(RUN + "rows.npz"), np.load(RUN + "observations.npz")
w = ro["iw"] / ro["iw"].sum()
grp = ob["group"].astype(str)


def gls(y, C, A):
    """Return chi2 and the whitened-fit residual of y after columns A."""
    Ci = np.linalg.inv(C)
    r = y - A @ np.linalg.solve(A.T @ Ci @ A, A.T @ Ci @ y)
    return r @ Ci @ r, r


for g in lib.VISITS:
    d = lib.load(g)
    tab, row = lib.survey_table(g, d.lo, d.hi)
    use = np.flatnonzero(row >= 0)
    for k in ("lo", "hi", "wl", "F", "ld", "sd_white"):
        setattr(d, k, getattr(d, k)[use])
    rp = tab["rp/rs"].values[row[use]]
    lib.linear_fits(d, rp**2)
    truth, res = lib.ramp_truth(d)
    i = grp == g
    n = i.sum()
    assert np.allclose(ob["depth"][i], rp**2)
    m0 = w @ sp["mu"][:, i]
    pcs = np.linalg.svd((sp["mu"][:, i] - m0) * np.sqrt(w)[:, None], full_matrices=False)[2]
    A = np.vstack([np.ones(n), pcs[:12]]).T
    b = pd.read_csv(f"{SN}/nas_package/data/survey/hd189b_shared_noise/{g}_NRCALONG_R100_boot.csv")
    z = np.load(f"{SN}/nas_package/data/survey/hd189b_shared_noise/correlation.npz")
    s1 = 2 * b["rp/rs"].values * b["rp/rs_err_low"].values
    C = z["correlation"][np.ix_(i, i)] * np.outer(s1, s1)
    y = ob["depth"][i] - m0
    print(f"\n{g}: chi2 offset only {gls(y, C, A[:, :1])[0]:.1f}/{n - 1}, + 12 PCs {gls(y, C, A)[0]:.1f}/{n - 13}")
    # A. neighbour differences: real residual, fake dips, each against its own matrix
    D = np.diff(np.eye(n), axis=0)
    def rough(v, c):
        return np.sum((D @ v) ** 2) / np.trace(D @ c @ D.T)
    print(f"  neighbour-difference variance over the matrix's: real {rough(y, C):.2f}", end="; fake dips ")
    slow = lib.SlowSlope(d, truth, res.std(axis=1), SLOW_MIN, np.random.default_rng(1), n_mc=2)
    size2, K = slow.size2(res, np.cov(res)), lib.slow_kernel(d, SLOW_MIN)
    filt, used = lib.fake_dips(d)
    line = d.wl - d.wl.mean()
    rng = np.random.default_rng(3)
    rows = []
    for P in filt:
        bt = {}
        for mn in (0.0, 5):
            bl = max(1, round(mn / d.cad_min))
            bt[mn] = np.cov(np.stack([np.einsum("it,it->i", P, res[:, lib.block_index(d, bl, rng)]) for _ in range(4000)]).T)
        c = lib.regularised(bt[5], bt[0.0], "fast0.5")
        h = lib.slope_filter(d.wl, np.sqrt(np.diag(bt[0.0])))
        c = c + max(0, h @ bt[0.0] @ h + size2 * np.einsum("it,it->i", P @ K, P).mean() - h @ c @ h) * np.outer(line, line)
        v = np.einsum("it,it->i", P, d.F)
        rows.append((rough(v, c), gls(v, c, A[:, :1])[0] / (n - 1), gls(v, c, A)[0] / (n - 13)))
    rows = np.array(rows)
    print(np.round(rows[:, 0], 2), "mean %.2f" % rows[:, 0].mean())
    print("  chi2/dof of the dips, offset only", np.round(rows[:, 1], 2), "mean %.2f" % rows[:, 1].mean(), "| +12 PCs mean %.2f" % rows[:, 2].mean())
    # B. the two halves of the transit fitted apart: is the residual pattern the same in both?
    mid = float(d.epf["t0"])
    r12 = {}
    for lab, keep in (("first", d.t < mid), ("second", d.t >= mid)):
        # the transit's other half is dropped, the out-of-transit baseline on both sides is kept
        kk = keep | (d.f0[0] > 1 - 1e-6)
        P = np.empty((n, kk.sum()))
        for j in range(n):
            f0 = d.f0[j]
            gder = (lib.transit(d, j, rp[j] ** 2 + lib.DEPTH_STEP) - f0) / lib.DEPTH_STEP
            X = np.stack([gder, f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-float(d.epf["r1"]) * (d.t - d.t0_start))], axis=1)[kk]
            P[j] = np.linalg.pinv(X)[0]
        dep = np.einsum("it,it->i", P, d.F[:, kk])
        # P@f0 = 0 by construction, so dep is the change from the production depth
        r12[lab] = (dep, P, kk)
    a1, a2 = r12["first"][0], r12["second"][0]
    S = np.cov(res)
    full = lambda q: np.stack([np.bincount(np.flatnonzero(q[2]), q[1][j], len(d.t)) for j in range(n)])
    P1, P2 = full(r12["first"]), full(r12["second"])
    c11, c22, c12 = S * (P1 @ P1.T), S * (P2 @ P2.T), S * (P1 @ P2.T)
    Bdiff = c11 + c22 - c12 - c12.T
    sl = np.stack([np.ones(n), line], axis=1)
    c2 = gls(a1 - a2, Bdiff, sl)[0]
    print(f"  half difference (fast noise only, offset + slope free): chi2 {c2:.1f}/{n - 2} p {X2.sf(c2, n - 2):.2g}; error of a half {np.median(np.sqrt(np.diag(c11))) * PPM:.0f} ppm")
    M = np.eye(n) - A @ np.linalg.pinv(A)
    x1, x2 = M @ (y + a1), M @ (y + a2)
    obs = x1 @ x2 / np.trace(M)
    sim = rng.multivariate_normal(np.zeros(2 * n), np.block([[c11, c12], [c12.T, c22]]), 20000)
    s12 = ((sim[:, :n] @ M) * (sim[:, n:] @ M)).sum(1) / np.trace(M)
    print(f"  residual shared by the halves: {obs * PPM**2:+.0f} ppm^2, noise alone {s12.mean() * PPM**2:+.0f} +- {s12.std() * PPM**2:.0f}, P {np.mean(s12 >= obs):.3f}; excess = ({np.sqrt(max(0, obs - s12.mean())) * PPM:.0f} ppm)^2")
    # C. limb darkening: the bin-to-bin part of the table coefficients
    x = line / np.ptp(line) * 2
    smooth = np.stack([np.polynomial.legendre.legval(x, np.polynomial.legendre.legfit(x, d.ld[:, q], 4)) for q in (0, 1)], axis=1)
    e = copy.copy(d); e.ld = smooth
    lib.linear_fits(e, rp**2)
    dl = lib.fit(e, e.F, e.sd_white)[0] - lib.fit(d, d.F, d.sd_white)[0]
    print(f"  limb darkening: table minus smooth sd u1 {np.std(d.ld[:, 0] - smooth[:, 0]):.4f} u2 {np.std(d.ld[:, 1] - smooth[:, 1]):.4f}; smooth coefficients move the depths by sd {dl.std() * PPM:.1f} ppm; chi2 then {gls(y + dl, C, A[:, :1])[0]:.1f}, +12 PCs {gls(y + dl, C, A)[0]:.1f}")
    e = copy.copy(d); e.ld = d.ld + [0.05, 0.0]
    lib.linear_fits(e, rp**2)
    du = (lib.fit(e, e.F, e.sd_white)[0] - lib.fit(d, d.F, d.sd_white)[0]) / 0.05
    print(f"  d depth / d u1: median {np.median(du) * PPM:.0f} ppm per unit; 20 ppm per bin needs sd(u1) = {20e-6 / abs(np.median(du)):.3f}")
    # D. where the misfit sits; is it smooth in wavelength (an opacity) or bin to bin?
    r = gls(y, C, A[:, :1])[1]
    print("  residual autocorrelation at 1, 2, 3 bins:", [round(float(np.sum(r[k:] * r[:-k]) / np.sum(r**2)), 2) for k in (1, 2, 3)],
          "expected from the matrix", [round(float(np.trace(C, k) / np.trace(C)), 2) for k in (1, 2, 3)])
    np.savez(f"{SN}/reweight/resid_{g}.npz", wl=d.wl, lo=d.lo, hi=d.hi, r=r, y=y, C=C, A=A)
