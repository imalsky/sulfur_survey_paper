"""Shift of a fit's posterior means per unit ln k, and the error bar that uncertain rates put on them.

First order in ln k, the shift of the mean of q is the posterior covariance of q with d ln L / d ln k. The gradient is
regressed on the fit's parameters over the draws of adjoint.py, and the regression is taken with the covariance of the
whole posterior; the errors are bootstraps over the draws.

    python scratch/rate_errors/analyse.py CASE COLUMNS     from the vulcan-retrieval checkout
"""

import sys
from pathlib import Path

import numpy as np
from net import reactions

SIGMA_THERMAL, SIGMA_PHOTO = np.log(2.0), np.log(1.5)  # 1-sigma of ln k, as in the earlier WASP-39b study
N_BOOT = 1000
MAX_RESID = 0.5  # adjoints with a larger relative residual are rounding error


def load(case, columns):
    """Return (names, posterior theta, its weights, draws' theta, gradients per reaction, reactions, ln L pairs)."""
    post = np.load(Path("output/survey", f"{case}_all_nautilus", "nautilus_posterior.npz"))
    w = np.exp(post["log_w"] - post["log_w"].max())
    _, pairs = reactions()
    files = [np.load(f) for f in sorted(Path(columns).glob(f"{case}_???.npz"))]
    good = [f for f in files if f["ok"] and f["resid"] < MAX_RESID]
    g = np.array([[f["g"][r].sum() for _, r, _ in pairs] for f in good])
    ll = np.array([(f["log_l_fit"], f["log_l"]) for f in good])
    print(f"{len(files)} draws, {len(good)} usable")
    return [str(n) for n in post["param_names"]], post["theta"], w / w.sum(), np.array([f["theta"] for f in good]), g, pairs, ll


def quantities(names, theta):
    """The columns to report, as log10 or ln."""
    c = {n: theta[:, k] for k, n in enumerate(names)}
    return {
        "log10 S/C": (c["s_o"] - c["c_o"]) / np.log(10), "log10 S/O": c["s_o"] / np.log(10),
        "log10 C/O": c["c_o"] / np.log(10), "log10 S/H": (c["lnZ"] + c["s_o"]) / np.log(10),
        "log10 O/H": c["lnZ"] / np.log(10),
    }  # fmt: skip


def slopes(theta, w, q, th, g, u):
    """d<q>/d ln k per reaction: cov(q, theta) of the posterior times the draws' regression of g on theta."""
    m = w @ theta
    cov = (w * (q - w @ q)) @ (theta - m)
    a = np.column_stack([np.ones(len(th)), th - m]) * np.sqrt(u)[:, None]
    beta = np.linalg.lstsq(a / (s := np.linalg.norm(a, axis=0)), g * np.sqrt(u)[:, None], rcond=None)[0] / s[:, None]
    return cov @ beta[1:]


if __name__ == "__main__":
    case, columns = sys.argv[1:]
    names, theta, w, th, g, pairs, ll = load(case, columns)
    sig = np.array([SIGMA_PHOTO if p else SIGMA_THERMAL for _, _, p in pairs])
    move = ll[:, 1] - ll[:, 0]
    print(f"cold ln L minus the fit's: median {np.median(move):+.3f}, 5-95 % {np.percentile(move, [5, 95])}")
    use, m, sd = th - w @ theta, w @ theta, np.sqrt(w @ (theta - w @ theta) ** 2)
    print("usable draws against the posterior, mean offset in sd:", " ".join(f"{n} {v:+.2f}" for n, v in zip(names, use.mean(0) / sd, strict=True)))
    big = np.abs(g).max(1)
    print("largest gradient per draw, percentiles 50 90 100:", np.percentile(big, [50, 90, 100]))
    rng = np.random.default_rng(1)
    picks = rng.integers(len(th), size=(N_BOOT, len(th)))
    one = np.ones(len(th))
    for name, q in quantities(names, theta).items():
        sd = np.sqrt(w @ (q - w @ q) ** 2)
        s = slopes(theta, w, q, th, g, one) * sig
        boot = np.array([slopes(theta, w, q, th[p], g[p], one) * sig for p in picks])
        noise = boot.var(0)
        total = np.sqrt(max((s**2 - noise).sum(), 0.0))
        spread = np.sqrt(np.maximum((boot**2).sum(1) - 2 * noise.sum(), 0.0))
        print(f"\n{name}: fit's own sd {sd:.3f}; rates {total:.3f} (raw {np.sqrt((s**2).sum()):.3f}, bootstrap "
              f"{np.percentile(spread, 16):.3f}-{np.percentile(spread, 84):.3f}) = {total / sd:.2f} of it")
        for j in np.argsort(-np.abs(s))[:10]:
            print(f"  {s[j]:+.3f} +- {np.sqrt(noise[j]):.3f}  {pairs[j][0].strip()}{'  (light)' if pairs[j][2] else ''}")
