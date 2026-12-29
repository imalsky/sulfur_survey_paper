"""One charge curve for NRS1 from the three long-ramp sets, applied to each set: predicted ramp, gap and depth error; and HAT-P-12b's depth by reading.

python onecurve.py      (Eureka! python, from the survey folder). Curve: rate = true rate x g(charge), charge of the column summed over the trace.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modes as M  # noqa: E402

LONG = ("WASP-107b_G395H_nrs1", "HAT-P-1b_nrs1", "HAT-P-12b_nrs1")
DEG = 4


def points(tag):
    q, y, g, a, keep, sh, _ = M.load(tag)
    f = y[sh < 1e-6].mean(0)
    out = []
    for c in np.array_split(g, len(g) // 32):
        r = f[:, c].mean(1)
        out.append((r[0] + np.cumsum(r) - r / 2, r))
    return (q, y, g, a, keep, sh), out


def fit(sets):
    """ln rate = level(block) + polynomial in ln charge (zero at 50,000), all blocks together."""
    n = sum(len(s) for s in sets)
    rows, rhs, i = [], [], 0
    for s in sets:
        for x, r in s:
            u = np.log(x / 5e4)
            one = np.zeros((len(x), n))
            one[:, i] = 1
            rows.append(np.c_[np.stack([u**k for k in range(1, DEG + 1)], 1), one])
            rhs.append(np.log(r))
            i += 1
    c, *_ = np.linalg.lstsq(np.concatenate(rows), np.concatenate(rhs), rcond=None)
    return c[:DEG]


def g(p, x):
    u = np.log(x / 5e4)
    return np.exp(sum(v * u ** (k + 1) for k, v in enumerate(p)))


def predict(p, blocks):
    """First-pair shortfall, gap and depth error, %, from a 2 % dimming at the curve p."""
    a = np.zeros(4)
    for x, r in blocks:
        true = np.mean(r / g(p, x))
        n = len(x)
        t = np.arange(n) + 1.5
        lo, hi = (g(p, true * d * t) * true * d for d in (0.98, 1.0))
        h = (n + 1) // 2
        dep = lambda i: (1 - lo[i].sum() / hi[i].sum()) * 50 * 100  # % of the true depth  # noqa: E731, B023
        w = true
        a += w * np.array([dep(slice(0, h)) - dep(slice(h, n)), dep(slice(0, n)) - 100, hi[0] / hi[-1] * 100 - 100, 1])
    return a[:3] / a[3]


data = {t: points(t) for t in (*LONG, "WASP-166b_nrs1")}
for name, use in (("all three", LONG), ("G395H only", LONG[:2]), ("G395M only", LONG[2:])):
    p = fit([data[t][1] for t in use])
    print(f"curve from {name}: at 5, 10, 20, 30 thousand DN " + " ".join(f"{(g(p, x * 1e3) - 1) * 100:+.2f}" for x in (5, 10, 20, 30)))
    for t in data:
        v = predict(p, data[t][1])
        x, r = zip(*data[t][1], strict=True)
        seen = np.sum([i[0] for i in r]) / np.sum([i[-1] for i in r]) * 100 - 100
        print(f"   {t:22s} gap {v[0]:+.2f}, depth error {v[1]:+.2f}; first over last pair {v[2]:+.2f}, seen {seen:+.2f} %")
q, y, c, a, keep, sh = data["HAT-P-12b_nrs1"][0]
z = y[:, :, c].sum(2)
nbr = M.nbr
whole = nbr.dep(a, keep, z.sum(1))[0]
t = q["t"] if len(q["t"]) == len(sh) else np.arange(len(sh)).astype(float)
p = fit([data[k][1] for k in LONG])
f = z[sh < 1e-6].mean(0)
late = z[:, -10:].sum(1)
print("HAT-P-12b depth of each group of pairs minus the last ten, % of the depth (measured +- error | one-curve prediction)")
n = len(f)
for i in ([0], [1], [2, 3], [4, 5, 6], list(range(7, 11)), list(range(11, 15)), list(range(15, 19))):
    m, e, _ = M.S.gap(z[:, i].sum(1), late, a, keep, sh, t)
    s = 0
    w = 0
    for x, r in data["HAT-P-12b_nrs1"][1]:
        true = np.mean(r / g(p, x))
        tt = np.arange(n) + 1.5
        lo, hi = (g(p, true * d * tt) * true * d for d in (0.98, 1.0))
        d = lambda k: (1 - lo[k].sum() / hi[k].sum()) * 5000  # noqa: E731, B023
        s, w = s + true * (d(i) - d(slice(n - 10, n))), w + true
    print(f"   pairs {i[0] + 1}-{i[-1] + 1}: {m:+.2f} +- {e:.2f} | {s / w:+.2f}")
