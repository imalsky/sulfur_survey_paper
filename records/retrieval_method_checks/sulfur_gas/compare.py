"""ln Bayes factor and best fit of a run's model against the same model without some gases, on the run's own points.

    python compare.py CASE [GASES ...]
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr, logsumexp

HERE = Path(__file__).resolve().parent
OFF = 600e-6
case = sys.argv[1]
z, o = np.load(HERE / f"{case}_points.npz"), np.load(HERE / f"{case}_observations.npz")
d = json.loads((HERE / f"{case}_config.json").read_text())
d = d.get("config", d)
g, names = o["group"].astype(str), list(z["names"])
th, log_v, saved = z["theta"], z["log_v"], z["log_l"]


def log_l(mu):
    out = np.full(len(mu), -0.5 * np.log(2 * np.pi * o["sigma"] ** 2).sum())
    chi = np.zeros(len(mu))
    for k in dict.fromkeys(g):
        q = g == k
        r, w = o["depth"][q] - mu[:, q], 1 / o["sigma"][q] ** 2
        c = r**2 @ w
        if k != d["offset_reference"]:
            big = w.sum()
            a, s = r @ w / big, np.sqrt(big)
            up, dn = log_ndtr(s * (OFF - a)), log_ndtr(s * (-OFF - a))
            c = c - big * a**2
            out += 0.5 * np.log(2 * np.pi / big) - np.log(2 * OFF) + up + np.log1p(-np.exp(np.minimum(dn - up, -1e-15)))
        out -= 0.5 * c
        chi += c
    return out, chi


def stats(ll):
    lw = log_v + ll
    lz = logsumexp(lw)
    w = np.exp(lw - lz)
    return lz, w, 1 / (w**2).sum()


full, chi0 = log_l(np.load(HERE / f"{case}_no_none.npz")["mu"])
rng = np.random.default_rng(1)
lz0, w0, e0 = stats(full)
_, ws, es = stats(saved)
print(f"{case}: {len(full)} points, {len(g)} bins; effective {es:.0f} in the run, {e0:.0f} recomputed; ln L recomputed less saved, posterior mean {ws @ (full - saved):.2f}, scatter {np.sqrt(ws @ (full - saved - ws @ (full - saved)) ** 2):.2f}; best chi2 {chi0.min():.1f}")
for gas in sys.argv[2:]:
    ll, chi = log_l(np.load(HERE / f"{case}_no_{gas}.npz")["mu"])
    lz, w, e = stats(ll)
    boot = []
    for _ in range(200):
        k = np.bincount(rng.integers(len(ll), size=len(ll)), minlength=len(ll))
        boot.append(logsumexp(log_v + full, b=k) - logsumexp(log_v + ll, b=k))
    print(f"  without {gas}: ln B {lz0 - lz:.2f} +- {np.std(boot):.2f}, best chi2 worse by {chi.min() - chi0.min():.1f}, effective rows {e:.0f}, largest weight {w.max():.3f}")
    for lab in ("lnZ", "c_o", "s_o", "lnKzz", "Tirr", "lnR0"):
        v = th[:, names.index(lab)]
        a, b = w0 @ v, w @ v
        print(f"      {lab:6s} {(b - a) / np.sqrt(w0 @ (v - a) ** 2):+.2f} sigma, width ratio {np.sqrt(w @ (v - b) ** 2 / (w0 @ (v - a) ** 2)):.2f}")
