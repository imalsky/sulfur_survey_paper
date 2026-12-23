"""Shift of each spot case from the spot-free fit, from pmc.py's samples: pmc_shift.py NAME[+NAME] OUT.npz

The unit is the spot-free posterior's own sigma. The error is the bootstrap scatter over the points. OUT keeps each point's
parameters and each case's normalised weights.
"""
import sys

import numpy as np
import pmc
import spots as S
from scipy.special import logsumexp

name, key = sys.argv[1], sys.argv[1].split("_")[0]
c = np.load(S.HERE / "runs" / name.split("+")[-1] / "cube.npz")
names = [str(k) for k in np.load(S.HERE / "runs" / name.split("+")[0] / "rows.npz")["names"]]
its = [dict(np.load(p)) for p in sorted((S.HERE / "pmc" / key).glob("it*.npz"))]
x, th = np.concatenate([i["x"] for i in its]), np.concatenate([i["theta"] for i in its])
n = np.array([len(i["x"]) for i in its])
lq = logsumexp(np.stack([np.log(a / n.sum()) + pmc.log_q((i["p"], i["m"], i["c"]), x) for a, i in zip(n, its)]), axis=0)
lp = -0.5 * (x**2).sum(1) - 0.5 * x.shape[1] * np.log(2 * np.pi) - lq
cases = pmc.margins(np.concatenate([i["cube"] for i in its], axis=-1), np.concatenate([i["base"] for i in its]), c["f"], c["temps"], [str(v) for v in c["visits"]], key, float(c["teff"]))
W = {k: np.exp(lp + m - logsumexp(lp + m)) for k, m in cases.items()}
v = {q: th[:, names.index(p)] for q, p in S.PAR.items()}


def shift(w0, w, y):
    m0 = w0 @ y / w0.sum()
    return (w @ y / w.sum() - m0) / np.sqrt(w0 @ (y - m0) ** 2 / w0.sum())


rng = np.random.default_rng(0)
boot = [np.bincount(rng.integers(0, len(x), len(x)), minlength=len(x)) for _ in range(400)]
w0 = W["no spots"]
for k, w in W.items():
    s = {q: (shift(w0, w, y), np.std([shift(w0 * b, w * b, y) for b in boot])) for q, y in v.items()}
    ln_b = logsumexp(lp + cases[k]) - logsumexp(lp + cases["no spots"])
    print(f"{k:50s} ln B {ln_b:+5.2f} ESS {1 / (w**2).sum():4.0f}  " + "  ".join(f"{q} {a:+.2f}+-{e:.2f}" for q, (a, e) in s.items()))
np.savez_compressed(sys.argv[2], theta=th.astype(np.float32), names=names, cases=list(W), weight=np.stack(list(W.values())).astype(np.float32), n_per_round=n)
