"""Depth error that B gives with the pipeline's own weights, against a plain sum over the box and the ramp.

python weights.py    (Eureka! python, from the survey folder). Pixel by pixel from row_test's mean ramps outside transit, in blocks of 16
columns: jwst's ramp-fit weights (OLS_C, by each pixel's signal to noise) and the optimal profile weights of the extraction.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "row_test"))
import read as R  # noqa: E402

GAIN, NOISE = 1.4, 9.0  # e- per DN of a NIRSpec subarray pixel (rounded), and read noise in DN per read
STEPS = ((5, 0), (10, 0.4), (20, 1), (50, 3), (100, 6), (np.inf, 10))  # signal to noise below, power: Fixsen et al. 2000


def pair_weights(total, groups):
    """Weight of each reading pair in the slope of one ramp of ``groups`` readings with this many DN."""
    s = total * GAIN / np.sqrt((NOISE * GAIN) ** 2 + max(total, 0) * GAIN)
    p = next(p for lim, p in STEPS if s < lim)
    i, mid = np.arange(groups), (groups - 1) / 2
    w = np.abs((i - mid) / mid) ** p if p else np.ones(groups)
    x = i - (w @ i) / w.sum()
    c = w * x / (w @ x**2)  # slope = sum c * reading
    return -np.cumsum(c)[:-1]  # as a sum over pairs


def main():
    for name in R.VISITS:
        v = R.Visit(name)
        full = [np.load(R.HERE / f"{name}_{k}.npz") for k in (1, 2, 3)]
        good = np.all([i["good"] for i in full], 0)
        good[[150, 151, 621, 993]] = False
        blocks = np.concatenate([np.interp(i["t_ramp"], v.t, v.sh) for i in full]) < 1e-6
        ramp = np.concatenate([i["ramp"] for i in full])[blocks].astype(float).mean(0)  # [pair, row, column]
        g = len(ramp)
        t, mid = np.arange(g + 1) + 1.0, np.arange(g) + 1.5
        res = {k: [] for k in ("plain", "ramp weights", "ramp and profile weights", "profile weights")}
        for b in range(ramp.shape[2] // 16):
            c = np.flatnonzero(good & (np.arange(ramp.shape[2]) // 16 == b))
            if len(c) < 6:
                continue
            f = ramp[:, :, c].mean(2)
            num, den = {k: 0.0 for k in res}, {k: 0.0 for k in res}
            slope = f.mean(0)
            var = np.clip(slope, 0, None) / GAIN + 2 * NOISE**2 / g**2
            for r in range(f.shape[1]):
                if slope[r] <= 0:
                    continue
                p = np.polynomial.Chebyshev.fit(mid[1:], f[1:, r], 4)
                df = p(t[1:]) * t[1:] - p(t[:-1]) * t[:-1]
                ff = p(mid)
                w = pair_weights(f[:, r].sum(), g + 1)
                o = slope[r] / var[r]
                for k, a, s in (("plain", np.full(g, 1 / g), 1), ("ramp weights", w, 1), ("ramp and profile weights", w, o), ("profile weights", np.full(g, 1 / g), o)):
                    num[k] += s * (a @ df)
                    den[k] += s * (a @ ff)
            for k in res:
                res[k].append((num[k], den[k]))
        print(name, "depth error, %, light-weighted mean over columns:", "; ".join(f"{k} {(np.sum([i[0] for i in x]) / np.sum([i[1] for i in x]) - 1) * 100:+.3f}" for k, x in res.items()))
        d = np.array([[i[0] / i[1] for i in res[k]] for k in ("ramp and profile weights", "plain")]) * 100
        q = d[0] - d[1]
        print("   weights minus plain by column block: mean {:+.3f}, scatter {:.3f}, blue quarter {:+.3f}, red quarter {:+.3f}".format(q.mean(), q.std(), q[: len(q) // 4].mean(), q[-(len(q) // 4) :].mean()))


if __name__ == "__main__":
    main()
