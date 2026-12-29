"""Is the loss along the ramp set by the charge or by the reading? ln rate = level of a block + H(ln time + b ln light), outside transit.

python charge.py      (Eureka! python, from the survey folder). b = 1: charge; b = 0: time since the reset.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "row_test"))
from implied import SETS, nbr  # noqa: E402

HOT = {"HAT-P-1b_nrs1": (150, 151, 993, 1509), "WASP-107b_G395H_nrs1": (621, 929), "WASP-39b_nrs1": ()}
for v in ("WASP-107b_G395H", "HAT-P-1b"):
    SETS[f"{v}_nrs2"], HOT[f"{v}_nrs2"] = (Path(f"/scratch/imalsky/unknowns/nir/{v}_nrs2.npz"), v), ()
NRS1, NRS2 = tuple(SETS)[:3], tuple(SETS)[3:]
SIZE, GRID = 24, np.linspace(-2, 4, 121)


def load(tag):
    """Rate [block, pair], light and brightest pixel's level of blocks of columns."""
    path, real = SETS[tag][0], np.load
    q = np.load(path)
    np.load = lambda p, *a, **k: real(path if str(p).endswith(f"{tag}.npz") else p, *a, **k)
    sh = nbr.setup(tag)[3]
    np.load = real
    f = q["lin"][sh < 1e-6].astype(float).mean(0)
    good = q["good"].copy()
    good[list(HOT[tag])] = False
    if tag.endswith("nrs1"):
        good[:560] = False  # the faint blue end
    c = np.flatnonzero(good)
    b = [i for i in np.array_split(c, len(c) // SIZE)]
    return np.array([f[:, i].sum(1) / len(i) for i in b]), np.array([f[:, i].sum() / len(i) for i in b]), np.array([q["peak"][-1, i].mean() for i in b]) if "peak" in q else None


def fit(sets, skip, deg):
    """Best b over a grid; each set is (rate, light); H is shared by the sets."""
    best = []
    for b in GRID:
        x, y, lev, n = [], [], [], 0
        for r, f in sets:
            t = np.arange(r.shape[1])[skip:] + 1.5
            u = np.log(t)[None] + b * np.log(f)[:, None]
            x.append(u.ravel())
            y.append(np.log(r[:, skip:]).ravel())
            lev.append((np.arange(len(r))[:, None] + np.zeros(len(t))).ravel() + n)
            n += len(r)
        x, y, lev = np.concatenate(x), np.concatenate(y), np.concatenate(lev).astype(int)
        x = 2 * (x - x.min()) / np.ptp(x) - 1
        p = np.stack([x**k for k in range(1, deg + 1)], 1)
        c = np.bincount(lev)
        off = lambda v: v - (np.bincount(lev, v) / c)[lev]  # noqa: B023, E731
        p, y = np.stack([off(v) for v in p.T], 1), off(y)
        z = y - p @ np.linalg.lstsq(p, y, rcond=None)[0]
        best.append(z @ z)
    return GRID[np.argmin(best)], np.array(best)


def main():
    data = {t: load(t) for t in SETS}
    rng = np.random.default_rng(1)
    for kind, i in (("light of the column", 1), ("brightest pixel", 2)):
        print(f"== {kind}")
        for name, tags in [(t, (t,)) for t in SETS] + [("WASP-107b and HAT-P-1b", NRS1[:2]), ("all three", NRS1), ("the two, NRS2", NRS2)]:
            if any(data[k][i] is None for k in tags):
                continue
            for skip, deg in ((0, 4), (1, 4), (1, 3), (2, 3)):
                s = [(data[t][0], data[t][i]) for t in tags]
                b, x2 = fit(s, skip, deg)
                draws = []
                for _ in range(40):
                    d = []
                    for r, f in s:  # runs of four blocks redrawn together
                        k = (rng.integers(0, len(r), len(r) // 4 + 1)[:, None] + np.arange(4)).ravel()[: len(r)] % len(r)
                        d.append((r[k], f[k]))
                    draws.append(fit(d, skip, deg)[0])
                n = sum(r[:, skip:].size for r, _ in s)
                print(f"   {name:24s} light x{max(f.max() for _, f in s) / min(f.min() for _, f in s):.2f}, first {skip} left out, degree {deg}: b {b:+.2f} +- {np.std(draws):.2f}; scatter {1e2 * (x2.min() / n) ** 0.5:.3f} %, at b = 0 {1e2 * (np.interp(0, GRID, x2) / n) ** 0.5:.3f}, at b = 1 {1e2 * (np.interp(1, GRID, x2) / n) ** 0.5:.3f}", flush=True)


if __name__ == "__main__":
    main()
