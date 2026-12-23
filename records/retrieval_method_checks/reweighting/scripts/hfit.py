"""lnR0's conditional density of a run's rows, its centre fitted as a smooth function of the other parameters."""
import numpy as np


def conditional(run):
    """Return ln of the likelihood integrated over lnR0 and the offsets, lnR0's conditional shift and width, and the groups' terms."""
    x0 = np.zeros(len(run.mu))
    terms = [run.group_terms(g, np.ones((run.g == g).sum()), x0) for g in run.groups]
    rt, tt = (sum(t[k] for t in terms) for k in (1, 2))
    return run.log_l(terms), rt / tt, 1 / np.sqrt(tt), terms


def log_h(run, order2=True):
    """Return ln h(x | theta) of each row's own lnR0, and the scatter about the fitted centre in units of the width."""
    _, dx, sd, _ = conditional(run)
    ok = np.isfinite(dx) & np.isfinite(sd)
    iw = np.where(ok, run.iw, 0) / run.iw[ok].sum()
    y, sd = np.where(ok, -dx, 0), np.where(ok, sd, 1)  # the row's lnR0 less the conditional mean under the spectra in run
    j = [i for i, n in enumerate(run.names) if n != "lnR0"]
    z = run.th[:, j]
    mu = iw @ z
    z = np.clip((z - mu) / np.sqrt(iw @ (z - mu) ** 2), -4, 4)
    a = np.hstack([np.ones((len(z), 1)), z, *([z**2, *[z[:, [i]] * z[:, i + 1 :] for i in range(z.shape[1] - 1)]] if order2 else [])])
    w = iw / sd**2
    w = w / w.sum()
    s = a * w[:, None]
    coef = np.linalg.solve(s.T @ a + 1e-6 * np.eye(a.shape[1]), s.T @ y)
    r = (y - a @ coef) / sd
    k = max(1.0, np.sqrt(iw @ r**2))
    return np.where(ok, -0.5 * (r / k) ** 2 - np.log(k * sd), np.nan), np.sqrt(iw @ r**2)
