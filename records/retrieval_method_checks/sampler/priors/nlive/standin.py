"""Stand-in posterior for the n_live check: nautilus at production settings on a D-dim target with an exact evidence.

Target on the unit box (uniform prior), a mixture density L(x) = sum_k w_k p_k(x), times a -inf hole:
  - main mode (w 0.91): correlated Gaussian, sd 0.04-0.08, centred at 0.5;
  - narrow mode (w 0.09): shifted +0.15 in dims 0-2 with sd 0.012 there (a second chemistry solution);
  - dims 3-4: a banana (unit-Jacobian shear x4 -> x4 + b ((x3-0.5)^2 - s^2)) on both modes;
  - dim 5: mass piled on the lower edge (half-normal, sd 0.05) for both modes (a Kzz-like floor);
  - a hole: L = 0 where x6 + x7 > 1 + 1.8 sd (a T-P-window-like rejection), about 3-4% of the mass.
Z_true is the mass inside the box and outside the hole, from 2e7 exact draws.
Usage: standin.py D n_live seed out.json sd_narrow
"""

import json
import sys
import time

import numpy as np
from scipy.special import logsumexp

D, N_LIVE, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
SD_NARROW = float(sys.argv[5])
W_NARROW = 0.09
SHIFT = 0.15
D_MAX = 24  # the target is drawn once at D_MAX; a D-dim run takes its leading block, so only D changes
BANANA_B = 8.0
SD_FLOOR = 0.05
N_BATCH = 1584  # production: 3 x 528 lanes
F_LIVE, ENLARGE, N_EFF = 0.03, 1.3, 5000

g = np.random.default_rng(12345)  # the target never depends on the run seed
sd = g.uniform(0.04, 0.08, D_MAX)[:D]
a = g.normal(size=(D_MAX, 3)) / np.sqrt(3.0)  # three strong degeneracies
c = 0.25 * np.eye(D_MAX) + a @ a.T
corr = (c / np.sqrt(np.outer(np.diag(c), np.diag(c))))[:D, :D]
corr[5, :] = corr[:, 5] = 0.0
corr[5, 5] = 1.0
cov_main = corr * np.outer(sd, sd)
mu_main = np.full(D, 0.5)
mu_nar = mu_main.copy()
mu_nar[:3] += SHIFT
cov_nar = cov_main.copy()
cov_nar[:3, :] = cov_nar[:, :3] = 0.0
cov_nar[np.arange(3), np.arange(3)] = SD_NARROW**2
s3 = sd[3]
hole_c = 1.0 + 1.8 * np.sqrt(sd[6] ** 2 + sd[7] ** 2)


def _gauss_logpdf(y, mu, cov):
    keep = np.arange(D) != 5
    c = cov[np.ix_(keep, keep)]
    L = np.linalg.cholesky(c)
    r = np.linalg.solve(L, (y[:, keep] - mu[keep]).T)
    return -0.5 * (r**2).sum(0) - np.log(np.diag(L)).sum() - 0.5 * (D - 1) * np.log(2 * np.pi)


def log_like(x):
    """Return the log-likelihood of the stand-in target at the points x [n, D]; -inf inside the hole."""
    x = np.atleast_2d(x)
    y = x.copy()
    y[:, 4] = x[:, 4] - BANANA_B * ((x[:, 3] - 0.5) ** 2 - s3**2)  # inverse shear
    floor = np.log(2.0) - 0.5 * (x[:, 5] / SD_FLOOR) ** 2 - np.log(SD_FLOOR * np.sqrt(2 * np.pi))
    lp = logsumexp(
        [
            np.log(1 - W_NARROW) + _gauss_logpdf(y, mu_main, cov_main),
            np.log(W_NARROW) + _gauss_logpdf(y, mu_nar, cov_nar),
        ],
        axis=0,
    )
    out = lp + floor
    out[x[:, 6] + x[:, 7] > hole_c] = -np.inf
    return out


def draw(n, rng):
    """Draw n exact samples of the target, ignoring the box and the hole; return them and a narrow-mode flag."""
    keep = np.arange(D) != 5
    nar = rng.uniform(size=n) < W_NARROW
    x = np.empty((n, D))
    for flag, mu, cov in ((False, mu_main, cov_main), (True, mu_nar, cov_nar)):
        m = nar == flag
        c = cov[np.ix_(keep, keep)]
        x[np.ix_(m, keep)] = rng.multivariate_normal(mu[keep], c, size=m.sum())
    x[:, 5] = np.abs(rng.normal(0, SD_FLOOR, n))
    x[:, 4] += BANANA_B * ((x[:, 3] - 0.5) ** 2 - s3**2)
    return x, nar


def in_narrow(x):
    """Return a mask of the points x that belong to the narrow mode."""
    # In narrow-mode sd units the main mode sits about 12 sd away in dims 0-2, so the split is clean.
    return np.linalg.norm(x[:, :3] - mu_nar[:3], axis=1) < 6 * SD_NARROW


def truth():
    """Return the true log evidence, narrow-mode weight and posterior mean, from exact draws."""
    rng = np.random.default_rng(999 + D)
    inside = nar_in = n_tot = 0
    xsum = np.zeros(D)
    for _ in range(20):
        x, _ = draw(1_000_000, rng)
        ok = np.all((x >= 0) & (x <= 1), axis=1) & (x[:, 6] + x[:, 7] <= hole_c)
        inside += ok.sum()
        nar_in += (ok & in_narrow(x)).sum()
        xsum += x[ok].sum(0)
        n_tot += len(x)
    return np.log(inside / n_tot), nar_in / inside, xsum / inside


if __name__ == "__main__":
    import nautilus

    t0 = time.time()
    logz_true, w_nar_true, mean_true = truth()
    s = nautilus.Sampler(
        lambda z: z,
        log_like,
        n_dim=D,
        n_live=N_LIVE,
        n_update=N_LIVE // 2,
        enlarge_per_dim=ENLARGE,
        n_networks=4,
        n_batch=N_BATCH,
        vectorized=True,
        pass_dict=False,
        seed=SEED,
    )
    s.run(f_live=F_LIVE, n_eff=N_EFF, discard_exploration=True, verbose=False)
    pts, logw, logl = s.posterior()
    w = np.exp(logw - logsumexp(logw))
    nar = in_narrow(pts)
    res = dict(
        sd_narrow=SD_NARROW,
        D=D,
        n_live=N_LIVE,
        seed=SEED,
        logz=float(s.log_z),
        logz_true=float(logz_true),
        dlogz=float(s.log_z - logz_true),
        w_narrow=float(w[nar].sum()),
        w_narrow_true=float(w_nar_true),
        n_like=int(s.n_like),
        n_eff=float(s.n_eff),
        mean_err_sd=float(np.max(np.abs(w @ pts - mean_true) / sd)),
        seconds=time.time() - t0,
    )
    json.dump(res, open(OUT, "w"))
    print(json.dumps(res))
