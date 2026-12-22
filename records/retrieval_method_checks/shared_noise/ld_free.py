"""Limb darkening error per bin, measured from the light curves: does it carry the F322W2 residual?"""
import copy
import numpy as np
import lib
SN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise"
for g in lib.VISITS:
    d = lib.load(g); z = np.load(f"{SN}/reweight/resid_{g}.npz")
    tab, row = lib.survey_table(g, d.lo, d.hi); use = np.flatnonzero(row >= 0)
    for k in ("lo", "hi", "wl", "F", "ld", "sd_white"): setattr(d, k, getattr(d, k)[use])
    rp2 = tab["rp/rs"].values[row[use]] ** 2
    e = copy.copy(d); e.ld = d.ld + [0.01, 0]
    n = len(rp2); dep, du, P1s, Pus = [np.empty(n) for _ in range(2)] + [np.empty((n, len(d.t))) for _ in range(2)]
    for j in range(n):
        f0 = lib.transit(d, j, rp2[j]); gd = (lib.transit(d, j, rp2[j] + 1e-5) - f0) / 1e-5; gu = (lib.transit(e, j, rp2[j]) - f0) / 0.01
        X = np.stack([gd, gu, f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-float(d.epf["r1"]) * (d.t - d.t0_start))], axis=1)
        Q = np.linalg.pinv(X); P1s[j], Pus[j] = Q[0], Q[1]
        dep[j], du[j] = Q[0] @ d.F[j], Q[1] @ d.F[j]
    lib.linear_fits(d, rp2); truth, res = lib.ramp_truth(d); S = np.cov(res)
    Cu, Cd = S * (Pus @ Pus.T), S * (P1s @ P1s.T)
    A = z["A"]; one = A[:, :1]
    def chi(y, C, A):
        Ci = np.linalg.inv(C); r = y - A @ np.linalg.solve(A.T @ Ci @ A, A.T @ Ci @ y); return r @ Ci @ r
    W = np.linalg.inv(Cu); o = np.ones(n)
    print(g, "u1 error of one bin %.4f, scatter %.4f, mean %+.4f +- %.4f, chi2 about a constant %.1f/%d" % (np.median(np.sqrt(np.diag(Cu))), du.std(), (W @ du).sum() / W.sum(), W.sum() ** -.5, chi(du, Cu, one), n - 1))
    print("   depth with u1 free: chi2 offset only %.1f/%d, +12 PCs %.1f/%d; error of a bin %.0f ppm; corr(du1, residual) %+.2f" % (chi(z["y"] + dep, Cd, one), n - 1, chi(z["y"] + dep, Cd, A), n - 13, np.median(np.sqrt(np.diag(Cd))) * 1e6, np.corrcoef(du, z["r"])[0, 1]))
