"""Verdict on the new planets against new_planets_marks.txt: summed hidden-SO2 score, its expected value and the false-alarm rate."""
from pathlib import Path

import numpy as np

H = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/excess/new_giants")
rng = np.random.default_rng(3)
z = [np.load(H / f"{p}.npz") for p in ("tres4b", "hatp11b", "ltt9779b")]
weak = [q for q in z if np.median(q["with_gas"]) < 10]
real = sum(float(q["score"]) for q in weak)
a, b = (sum(rng.choice(q[k], 100000) for q in weak) for k in ("with_gas", "without"))
print(f"{len(weak)} planets: sum {real:.2f}; expected (16, 50, 84 %) {np.percentile(a, [16, 50, 84]).round(2)}, mean {a.mean():.2f}; SO2-free sums as high {(b >= real).mean():.4f}")


def bump(p):
    """SO2-shaped bump at 4.05 um and the bump the chemistry predicts from the other bins, ppm (as bump.py; shape of a constant SO2 amount of 1e-6)."""
    root = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
    f, g = np.load(root / f"scratch/excess/fresh/{p}.npz"), np.load(root / f"scratch/excess/fresh/gone_{p}.npz")
    o = np.load(root / f"output/survey/{p}_all_nautilus/observations.npz")
    s, y, wl, group = o["sigma"], o["depth"], o["wl"], o["group"].astype(str)
    c = s[:, None] * o["correlation"] * s
    for q in dict.fromkeys(group):
        c = c + (600e-6 / 3**0.5) ** 2 * np.outer(group == q, group == q)
    mu, m0 = f["mu"][g["use"]], g["SO2"]
    chi2 = lambda e, m: np.einsum("ij,jk,ik->i", e, np.linalg.inv(m), e)
    k = np.logical_not((o["wl_lo"] >= 3.93) & (o["wl_hi"] <= 4.16))
    prior = 0.5 * chi2(y - mu, c)
    # the prediction uses the model with SO2, the bump the one without
    w1, w0 = (prior - 0.5 * chi2((y - m)[:, k], c[np.ix_(k, k)]) for m in (mu, m0))
    w1, w0 = (np.exp(a - a.max()) / np.exp(a - a.max()).sum() for a in (w1, w0))
    each = (mu - m0)[:, (wl > 3.9) & (wl < 4.2)].max(1)
    pred = w1 @ each
    m = w0 @ m0
    ci = np.linalg.inv(c + (m0 - m).T @ (w0[:, None] * (m0 - m)))
    e = np.median(f["add"][:, list(f["gases"].astype(str)).index("SO2"), 3], 0)
    t = np.where((wl > 3.8) & (wl < 4.3), e / e[(wl > 3.9) & (wl < 4.2)].max(), 0)
    var = 1 / (t @ ci @ t)
    return var * (t @ ci @ (y - m)) * 1e6, var**0.5 * 1e6, pred * 1e6


old = [line.replace("+-", " ").replace("ppm; chemistry predicts", " ").split() for line in (H.parent / "bump.log").read_text().splitlines() if "predicts" in line]
rows = [(q[0], float(q[3]), float(q[4]), float(q[5])) for q in old]
new = [(p, *bump(p)) for p in ("tres4b", "hatp11b", "ltt9779b")]
for q in new:
    print("%-9s bump %4.0f +- %3.0f ppm; chemistry predicts %4.1f" % q)
for name, use in (("old", rows), ("old and new", rows + new), ("the same without HAT-P-26b", [q for q in rows + new if q[0] != "hatp26b"])):
    y, s, x = (np.array([q[i] for q in use]) for i in (1, 2, 3))
    a = np.stack([np.ones_like(x), x], 1) / s[:, None]
    v = np.linalg.inv(a.T @ a)
    b = v @ a.T @ (y / s)
    print(f"{name}, {len(x)} planets: slope {b[1]:.2f} +- {v[1, 1] ** 0.5:.2f}, at zero predicted {b[0]:.0f} +- {v[0, 0] ** 0.5:.0f} ppm, chi2 {(((y - b[0] - b[1] * x) / s) ** 2).sum():.1f}")
q = np.array([r[1:3] for r in new])
print(f"common bump of the new planets {(q[:, 0] / q[:, 1] ** 2).sum() / (1 / q[:, 1] ** 2).sum():.0f} +- {(1 / q[:, 1] ** 2).sum() ** -0.5:.0f} ppm")
