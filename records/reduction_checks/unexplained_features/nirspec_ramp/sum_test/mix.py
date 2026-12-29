"""Share of missing counts on top of B, from the nine row groups, and what it does to the size; and the pipeline's weights.

python mix.py     (Eureka! python, from the survey folder). Data: row_test's files. Missing counts fall off along the ramp as exp(-pair / tau).
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "row_test"))
import read as R  # noqa: E402
from implied import response  # noqa: E402


def smooth_gap(f, deg=4, skip=1):
    p = np.array([response(v, skip, deg) for v in f.T])
    return p[:, 0] - p[:, 1], p[:, 2]


def predict(f, miss):
    """Gap per group, %: B from the ramp with the missing counts put back, plus their own gap."""
    h = (len(f) + 1) // 2
    g, _ = smooth_gap(f + miss)
    own = miss[:h].sum(0) / f[:h].sum(0) - miss[h:].sum(0) / f[h:].sum(0)
    return g + own * 100


def main():
    data = {}
    for name in R.VISITS:
        v = R.Visit(name)
        if name == "HAT-P-1b":
            for m in v.masks:  # the columns with a hot pixel
                m[:, [150, 151, 993]] = False
            full = [np.load(R.HERE / f"{name}_{k}.npz") for k in (1, 2, 3)]
            out = np.concatenate([i["out"] for i in full])
            v.early = np.stack([out[:, :2].sum(1)[:, m].sum(1) for m in v.masks], 1).astype(float)
            v.late = np.stack([out[:, 2:].sum(1)[:, m].sum(1) for m in v.masks], 1).astype(float)
            blocks = np.concatenate([np.interp(i["t_ramp"], v.t, v.sh) for i in full]) < 1e-6
            ramp = np.concatenate([i["ramp"] for i in full])[blocks].mean(0)
            v.ramp = np.stack([ramp[:, m].sum(1) for m in v.masks], 1).astype(float)
            v.count = np.array([m.sum() for m in v.masks])
        y, cov, _ = v.gaps({"WASP-107b_G395H": 0.0206, "HAT-P-1b": 0.01387}[name], True)
        data[name] = (y, np.linalg.inv(cov), v.ramp, v.count)
    print("== B alone, hot columns out: chi-square " + ", ".join(f"{n} {(y - predict(f, 0 * f)) @ c @ (y - predict(f, 0 * f)):.1f} for 9" for n, (y, c, f, _) in data.items()))
    for law in ("same number in each pixel", "in step with the light"):
        for tau in (0.7, 2, 5):
            res = {}
            grid = np.linspace(-1.5, 1.5, 61)  # missing counts, % of the summed trace's light
            tot = np.zeros(len(grid))
            for name, (y, ci, f, count) in data.items():
                shape = np.exp(-np.arange(len(f)) / tau)[:, None]
                part = count / count.sum() if law[0] == "s" else f.sum(0) / f.sum()
                x2 = []
                for s in grid:
                    miss = s / 100 * f.sum() * shape / shape.sum() * part
                    d = y - predict(f, miss)
                    x2.append(d @ ci @ d)
                res[name] = np.array(x2)
                tot += res[name]
            for name, x2 in [*res.items(), ("both", tot)]:
                q = np.polyfit(grid[max(0, x2.argmin() - 6) : x2.argmin() + 7], x2[max(0, x2.argmin() - 6) : x2.argmin() + 7], 2)
                best = -q[1] / 2 / q[0]
                text = f"   {law}, tau {tau} pairs, {name}: missing {best:+.3f} +- {q[0] ** -0.5:.3f} % of the light, chi-square {np.polyval(q, best):.1f}"
                if name in data:
                    f, count = data[name][2:]
                    shape = np.exp(-np.arange(len(f)) / tau)[:, None]
                    part = count / count.sum() if law[0] == "s" else f.sum(0) / f.sum()
                    for lab, s in (("B alone", 0), ("with it", best)):
                        miss = s / 100 * f.sum() * shape / shape.sum() * part
                        size = response((f + miss).sum(1), 1, 4)[2] + s
                        text += f"; depth error {lab} {size:+.2f} %"
                print(text)


if __name__ == "__main__":
    main()
