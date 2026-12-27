"""Missing and hidden gases from the fresh draws of a planet's current fit (equal weights, today's spectrum).  python fresh_score.py PLANET"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

ROOT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
H = ROOT / "scratch/excess"
p = sys.argv[1]
f, gone = np.load(H / f"fresh/{p}.npz"), np.load(H / f"fresh/gone_{p}.npz")
o = np.load(ROOT / f"output/survey/{p}_all_nautilus/observations.npz")
ref = json.loads((ROOT / f"output/survey/{p}_all_nautilus/config.json").read_text())["offset_reference"]
g, s, y, wl = o["group"].astype(str), o["sigma"], o["depth"], o["wl"]
c = s[:, None] * (o["correlation"] if "correlation" in o else np.eye(s.size)) * s
for q in dict.fromkeys(g):
    if q != ref:
        c = c + (600e-6 / np.sqrt(3)) ** 2 * np.outer(g == q, g == q)
root = np.linalg.cholesky(c)
w = np.linalg.inv(root)
m, yy = f["mu"] @ w.T, w @ y
l0 = -0.5 * ((yy - m) ** 2).sum(1)
prior = -l0  # draws of this very fit: prior weight = 1 / likelihood
print(p, len(m), "draws; chi2", np.percentile(-2 * l0, [0, 50, 100]).round(1), "for", y.size, "bins")
add = np.nanmedian(f["add"], 0) @ w.T
rng = np.random.default_rng(1)


def lnb(v):
    e = v - m
    a = prior - 0.5 * (e**2).sum(1)
    t = np.tensordot(add, e.T, 1) - 0.5 * (add**2).sum(-1)[..., None]
    return logsumexp(t + a - logsumexp(a), axis=(1, 2)) - np.log(add.shape[1])


b = lnb(yy)
fk = np.array([lnb(m[rng.integers(len(m))] + rng.normal(size=y.size)) for _ in range(500)])
for i in np.argsort(-b)[:5]:
    print(
        f"  added {f['gases'][i]:5s} ln B {b[i]:.2f}; fakes as high {(fk[:, i] >= b[i]).mean():.3f}, any gas {(fk.max(1) >= b[i]).mean():.3f}"
    )
print("  added CS2 ln B", b[list(f["gases"]).index("CS2")].round(2), " SO2", b[list(f["gases"]).index("SO2")].round(2))
order = gone["use"]
for gas in ("CS2", "SO2", "H2S"):
    n = -0.5 * ((yy - gone[gas] @ w.T) ** 2).sum(1)
    a = prior[order] + n
    q = np.exp(a - logsumexp(a))
    print(
        f"  {gas} taken out: ln B for the gas {np.log(len(m)) - logsumexp(a):.2f}, effective draws {1 / (q**2).sum():.1f}"
    )
