"""Early minus late depth by distance from the trace's centre, against what each cause predicts from the ramps.

python read.py predict | depths      (Eureka! python, from the survey folder). ``predict`` uses only the light outside transit.
"""

import importlib.util
import os
import sys
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
VISITS = ("WASP-107b_G395H", "HAT-P-1b")
CLASSES = ((0, 0.5), (0.5, 1.5), (1.5, 3.5))  # distance from the centre, rows
NAMES = [f"{b} {c}" for b in ("faint", "middle", "bright") for c in ("centre", "next", "edge")]
LINE = (1.2e-5, 0.8)  # % of the depth per electron in the column and integration, and its offset
GAIN = 2.14  # the unit of the line: electrons of the Stage 3 spectra per DN summed here
MEAN = 20
spec = importlib.util.spec_from_file_location("nbr", "records/reduction_checks/miri_count_rate/even_shift/nir_by_reading.py")
nbr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nbr)


class Visit:
    def __init__(self, name):
        s = [np.load(HERE / f"{name}_{k}.npz") for k in (1, 2, 3)]
        _, a, self.keep, self.sh = nbr.setup(f"{name}_nrs1")
        good = np.all([i["good"] for i in s], 0) & np.all([i["row"] == s[0]["row"] for i in s], 0)
        out = np.concatenate([i["out"] for i in s])
        t = np.concatenate([i["t"] for i in s])
        if len(out) != len(self.sh):
            raise ValueError(f"{name}: {len(out)} integrations, {len(self.sh)} in the light curve")
        far = abs(s[0]["row"] + np.arange(-4, 5)[:, None] - np.mean([i["yc"] for i in s], 0))
        flux = np.median(out[self.sh < 1e-6].sum(1), 0)[1:-1].sum(0)
        thirds = np.array_split(np.flatnonzero(good)[np.argsort(flux[good])], 3)
        self.masks = []
        for x in thirds:
            on = np.zeros_like(good)
            on[x] = True
            self.masks += [(far >= lo) & (far < hi) & on for lo, hi in CLASSES]
        self.early = np.stack([out[:, :2].sum(1)[:, m].sum(1) for m in self.masks], 1).astype(float)
        self.late = np.stack([out[:, 2:].sum(1)[:, m].sum(1) for m in self.masks], 1).astype(float)
        blocks = np.concatenate([np.interp(i["t_ramp"], t, self.sh) for i in s]) < 1e-6
        ramp = np.concatenate([i["ramp"] for i in s])[blocks].mean(0)
        self.ramp = np.stack([ramp[:, m].sum(1) for m in self.masks], 1).astype(float)  # [pair, group]
        self.count = np.array([m.sum() for m in self.masks])
        self.column = np.repeat([flux[x].mean() * GAIN for x in thirds], 3)
        self.level = np.stack([np.mean([i["level"] for i in s], 0)[-1][m].mean() for m in self.masks])
        self.u, self.t = a[:, 1], t

    def predict(self):
        """% of the depth, early minus late, for A to D."""
        f, g = self.ramp, len(self.ramp)
        half = (g + 1) // 2
        a = (f[half:].mean(0) / f[:half].mean(0) - 1) * 100
        s = np.cumsum(f, 0) - f / 2
        x = np.stack([np.gradient(np.log(y), np.log(z)) * 100 for y, z in zip(f.T, s.T)], 1)
        w = lambda v, k: (v[k] * f[k]).sum(0) / f[k].sum(0)  # noqa: E731
        b = w(x, slice(None, half)) - w(x, slice(half, None))
        return {"A": a, "B": b, "C": self.level / 1e4, "D": LINE[0] * self.column - LINE[1], "D, no offset": LINE[0] * self.column}

    def design(self, depth):
        shape = self.sh / (1 - depth * self.sh)
        return np.c_[np.ones(len(self.u)), self.u, self.u**2, np.gradient(self.sh, self.t) / 100, -shape]

    def gaps(self, depth, transit):
        """Gap per group in % of the depth and its covariance; without ``transit``, only the covariance, from the light outside it."""
        x, y = self.design(depth), np.log(self.early / self.late)
        use = self.keep if transit else self.keep & (self.sh < 1e-6)
        cols = x.shape[1] if transit else 3
        res, coef, ok = np.empty_like(y), np.empty((cols, 9)), np.empty(y.shape, bool)
        for k in range(9):
            q = use.copy()
            for _ in range(4):
                c = np.linalg.lstsq(x[q][:, :cols], y[q, k], rcond=None)[0]
                r = y[:, k] - x[:, :cols] @ c
                q = use & (abs(r) < 4 * 1.4826 * np.median(abs(r[q])))
            res[:, k], coef[:, k], ok[:, k] = r, c, q
        r = res[ok.all(1)]
        n = len(r) // MEAN
        growth = r[: n * MEAN].reshape(n, MEAN, 9).mean(1).std(0) * np.sqrt(MEAN) / r.std(0)
        sd = r.std(0) * np.maximum(growth, 1)
        unit = np.linalg.inv(x[self.keep].T @ x[self.keep])[-1, -1]
        cov = np.corrcoef(r.T) * np.outer(sd, sd) * unit / depth**2 * 1e4
        return (coef[-1] / depth * 100 if transit else None), cov, growth


def fit(y, cov, m):
    """Best strength, its error and chi-square of template m."""
    ci = np.linalg.inv(cov)
    v = 1 / (m @ ci @ m)
    k = v * (m @ ci @ y)
    return k, v**0.5, (y - k * m) @ ci @ (y - k * m)


def main():
    fmt = lambda v: " ".join(f"{i:+7.2f}" for i in v)  # noqa: E731
    p, cov, gap = {}, {}, {}
    print(" " * 30 + "  ".join(NAMES))
    for name in VISITS:
        v = Visit(name)
        depth = {"WASP-107b_G395H": 0.0206, "HAT-P-1b": 0.01387}[name]
        p[name] = v.predict()
        gap[name], cov[name], growth = v.gaps(depth, sys.argv[1] == "depths")
        print(f"== {name}: pairs {len(v.ramp)}, columns' light (e-) {v.column[::3].round()}, last level (DN) {v.level.round()}")
        print("   share of light, %       ", fmt(v.ramp.sum(0) / v.ramp.sum() * 100))
        print("   missing, DN a pixel     ", fmt(((v.ramp[len(v.ramp) // 2 + len(v.ramp) % 2 :].mean(0) - v.ramp) .clip(0).sum(0)) / v.count))
        for k, m in p[name].items():
            print(f"   predicted {k:14s}", fmt(m))
        print("   error, %                ", fmt(np.diag(cov[name]) ** 0.5), "noise growth", fmt(growth))
        if gap[name] is not None:
            print("   MEASURED gap, %         ", fmt(gap[name]))
    both = np.zeros((18, 18))
    both[:9, :9], both[9:, 9:] = cov[VISITS[0]], cov[VISITS[1]]
    t = {k: np.concatenate([p[v][k] for v in VISITS]) for k in p[VISITS[0]]}
    print("== chi-square between two causes' predictions, both planets (C and D at their best strength; 9 separates)")
    for a, b in permutations(t, 2):
        if b in "AB":
            d = t[a] - t[b]
            c = d @ np.linalg.inv(both) @ d
        else:
            c = fit(t[a], both, t[b])[2]
        if a in "AB":
            print(f"   truth {a}, tried {b}: {c:.1f}")
    if sys.argv[1] != "depths":
        return
    for label, pick in (("both", slice(None)), (VISITS[0], slice(0, 9)), (VISITS[1], slice(9, 18))):
        y, c = np.concatenate([gap[v] for v in VISITS])[pick], both[pick, pick]
        ci = np.linalg.inv(c)
        n = len(y)
        print(f"== {label}: no gap chi-square {y @ ci @ y:.1f} for {n}; one gap for all {fit(y, c, np.ones(n))[0]:.2f} +- {fit(y, c, np.ones(n))[1]:.2f}, {fit(y, c, np.ones(n))[2]:.1f} for {n - 1}")
        for k in t:
            m = t[k][pick]
            s, e, x = fit(y, c, m)
            one = (y - m) @ ci @ (y - m)
            print(f"   {k:14s} strength {s:+.2f} +- {e:.2f}, chi-square {x:.1f} for {n - 1} (p {chi2.sf(x, n - 1):.4f})" + (f"; at strength 1 {one:.1f} for {n} (p {chi2.sf(one, n):.4f})" if k in "AB" else ""))
        for lab, cl in (("centre", 0), ("next", 1), ("edge", 2)):
            i = np.arange(n) % 3 == cl
            print(f"   {lab}: {fit(y[i], c[np.ix_(i, i)], np.ones(i.sum()))[0]:+.2f} +- {fit(y[i], c[np.ix_(i, i)], np.ones(i.sum()))[1]:.2f}")


if __name__ == "__main__":
    main()
