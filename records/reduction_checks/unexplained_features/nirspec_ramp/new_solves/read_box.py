"""Read the new solves with the finished fit's rows, by one weight for both. python read_box.py OUT

The finished rows are draws of the fit's own posterior, so their proposal density is prior x likelihood(K = 0) / Z0 and they count as
as many points as their weights are worth. Z0 follows from the points themselves (bridge sampling).
"""

import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from solves_box import STRENGTHS, log_prior, log_q  # noqa: E402

TAIL_SHARE = 0.2


def pareto_k(w):
    """shift_fits.py's (Zhang & Stephens 2009)."""
    x = np.sort(w)
    m = int(min(TAIL_SHARE * len(x), 3 * np.sqrt(len(x))))
    y = x[-m:] - x[-m - 1]
    y = y[y > 0]
    n = len(y)
    grid = 30 + int(np.sqrt(n))
    b = 1 / y[-1] + (1 - np.sqrt(grid / (np.arange(1, grid + 1) - 0.5))) / 3 / y[int(n / 4 + 0.5) - 1]
    k = np.log1p(-b[:, None] * y).mean(axis=1)
    lp = n * (np.log(-b / k) - k - 1)
    post = 1 / np.exp(lp - lp[:, None]).sum(axis=1)
    return (np.log1p(-(b @ post) * y).mean() * n + 5) / (n + 10)


def weights(old, its, use_old):
    """ln weights [point, strength] of old and new points together, theta, and ln Z0."""
    x = np.concatenate(([old["x"]] if use_old else []) + [i["x"] for i in its])
    l = np.concatenate(([old["l"]] if use_old else []) + [i["l"] for i in its])
    th = np.concatenate(([old["theta"]] if use_old else []) + [i["theta"] for i in its])
    lp = log_prior(x)
    new = logsumexp(np.stack([np.log(len(i["x"])) + log_q((i["p"], i["m"], i["c"]), x) for i in its]), axis=0) if its else np.full(len(x), -np.inf)
    if not use_old:
        return (lp - new)[:, None] + l, th, np.nan
    w = old["iw"] / old["iw"].sum()
    n_old = 1 / (w**2).sum()
    copies = np.concatenate([np.log(n_old * w), np.zeros(len(x) - len(w))])  # an old row stands for this many draws
    z = float(old["lnz"])
    for _ in range(500):
        den = np.logaddexp(np.log(n_old) + lp + l[:, 0] - z, new)
        step = logsumexp(copies + lp + l[:, 0] - den) - z
        z += step
        if abs(step) < 1e-10:
            break
    return (copies + lp - den)[:, None] + l, th, z


def quantiles(v, w):
    i = np.argsort(v)
    return np.interp((0.16, 0.5, 0.84), np.cumsum(w[i]) - w[i] / 2, v[i])


def ratios(th, names):
    g = {k: th[:, names.index(k)] / np.log(10) for k in ("lnZ", "c_o", "s_o")}
    return {"S/C": g["s_o"] - g["c_o"], "S/O": g["s_o"], "C/O": g["c_o"], "O/H": g["lnZ"] + 1}


def main():
    out = Path(sys.argv[1])
    old = dict(np.load(out / "old.npz"))
    names = [str(k) for k in old["names"]]
    its = [dict(np.load(p)) for p in sorted(out.glob("it*.npz"))]
    b = old["iw"] / old["iw"].sum()
    base = {k: (b @ v, np.sqrt(b @ (v - b @ v) ** 2)) for k, v in ratios(old["theta"], names).items()}
    print("finished fit, log10 x solar, mean and sd:", {k: tuple(np.round(v, 3)) for k, v in base.items()})
    keep = {}
    for label, sets, use_old in [("old rows alone", [], True)] + [(f"old rows and rounds 0-{i}", its[: i + 1], True) for i in range(len(its))] + [("new points alone", its, False)]:
        lw, th, z = weights(old, sets, use_old)
        print(f"== {label}: {len(th)} points, ln Z0 {z:.2f} (nautilus {float(old['lnz']):.2f})")
        for j, s in enumerate(STRENGTHS):
            w = np.exp(lw[:, j] - logsumexp(lw[:, j]))
            r = ratios(th, names)
            text = "; ".join(f"{k} {w @ v - base[k][0]:+.3f} dex ({(w @ v - base[k][0]) / base[k][1]:+.2f}) [{', '.join(f'{q:+.2f}' for q in quantiles(v, w))}]" for k, v in r.items())
            print(f"   K = {s}: n {1 / (w**2).sum():.0f}, Pareto k {pareto_k(w):.2f}, ln Z {logsumexp(lw[:, j]) - logsumexp(lw[:, 0]):+.2f}: {text}")
            keep[label, s] = (w, r)


if __name__ == "__main__":
    main()
