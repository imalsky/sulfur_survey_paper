"""Shape: a step between two flat levels (break scanned over the bin edges) against a straight line, for ours - Zhang,
Fu - Zhang (corrected and uncorrected) and ours - Fu, with the pass bar's sigma (s5_fu.csv, s1_baseline.csv)."""

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
b = pd.read_csv(HERE / "logs" / "s1_baseline.csv")
fu = pd.read_csv(HERE / "logs" / "s5_fu.csv")
w = b.wave.to_numpy()
sig = b.sigma_bar.to_numpy()
pairs = {
    "ours-Z": b.d_emcee.to_numpy() - b.d_pub.to_numpy(),
    "Fu-Z": fu.d_fu_rebinned.to_numpy() - fu.d_zhang.to_numpy(),
    "Fu(uncorr)-Z": fu.d_fu_uncorrected.to_numpy() - fu.d_zhang.to_numpy(),
    "ours-Fu": b.d_emcee.to_numpy() - fu.d_fu_rebinned.to_numpy(),
}


def wls(A, y):
    """Weighted least squares: coefficients, chi2, covariance."""
    Aw = A / sig[:, None]
    c, *_ = np.linalg.lstsq(Aw, y / sig, rcond=None)
    return c, np.sum(((y - A @ c) / sig) ** 2), np.linalg.inv(Aw.T @ Aw)


n = len(w)
for k, y in pairs.items():
    _, c_off, _ = wls(np.ones((n, 1)), y)
    cl, c_line, _ = wls(np.c_[np.ones(n), w - w.mean()], y)
    best = None
    for j in range(2, n - 1):
        A = np.c_[np.arange(n) < j, np.arange(n) >= j].astype(float)
        c, chi, cov = wls(A, y)
        if best is None or chi < best[1]:
            best = (j, chi, c, cov)
    j, c_step, c, cov = best
    _, c_both, _ = wls(np.c_[np.arange(n) < j, np.arange(n) >= j, w - w.mean()].astype(float), y)
    step = c[1] - c[0]
    se = np.sqrt((cov[0, 0] + cov[1, 1] - 2 * cov[0, 1]) * c_step / (n - 2))
    nb = np.sum(np.arange(n) < j)
    sb = np.sum(np.sign(y[:j] - np.average(y, weights=1 / sig**2)) < 0)
    sr = np.sum(np.sign(y[j:] - np.average(y, weights=1 / sig**2)) > 0)
    print(
        f"{k:13s} chi2: offset {c_off:6.2f}, line {c_line:6.2f} ({cl[1]:+.1f} ppm/um), step {c_step:6.2f} at "
        f"{w[j] - 0.025:.2f} um ({step:+.1f} +- {se:.1f} ppm scaled), step + line {c_both:6.2f}; below the break "
        f"{sb}/{nb} under the mean, above {sr}/{n - nb} over it"
    )
    if k == "ours-Z":
        for jj in range(2, n - 1):
            A = np.c_[np.arange(n) < jj, np.arange(n) >= jj].astype(float)
            print("   break at %.2f um: chi2 %.2f" % (w[jj] - 0.025, wls(A, y)[1]))
