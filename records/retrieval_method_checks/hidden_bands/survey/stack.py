"""Is one gas missing from the full chemistry on many planets?  python stack.py [N_FAKE]   (after spectra.py)

For each planet the saved rows carry the fit's prior and any new likelihood: Z = sum_i pi_i L_i(y), pi_i = iw_i / L_i(the data they were drawn for).
With a gas added at amount x the same rows give Z_x = sum_i pi_i L_i(y - g_x), and B = mean of Z_x / Z over the amounts (flat in log, 1e-8 to 1e-2).
Over the survey, each gas is in excess on a fraction f of the planets: T = max over f of sum_p ln(1 - f + f B_p). Fakes are the model of a posterior row
plus correlated noise and offsets, put through the same steps, so nothing here leans on a linear model of the fit.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

ROOT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
HERE = ROOT / "scratch/excess"
RUNS = ROOT / "scratch/survey_checks/runs"
ROWS = {"hatp12b": "hatp12b_all_nautilus_partial", "hd189733b": "hd189733b_wide", "hd209458b": "hd209458b_all_nautilus_partial2",
        "wasp107b": "wasp107b_wide", "wasp39b": "wasp39b_wide"}  # fmt: skip
OFFSET = 600e-6 / np.sqrt(3)
N_FAKE = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
F = np.linspace(0, 1, 21)
MASK = [float(v) for v in sys.argv[2].split("-")] if len(sys.argv) > 2 else None  # leave a wavelength range (um) out
rng = np.random.default_rng(5)


def whitener(o, reference):
    g = o["group"].astype(str)
    c = o["sigma"][:, None] * (o["correlation"] if "correlation" in o else np.eye(g.size)) * o["sigma"]
    for q in dict.fromkeys(g):
        if q != reference:
            c = c + OFFSET**2 * np.outer(g == q, g == q)
    root = np.linalg.cholesky(c)
    return np.linalg.inv(root), root


lnb, real, fake, planets = [], [], [], []
for path in sorted((HERE / "out").glob("*.npz")):
    p = path.stem
    f = np.load(path)
    o = dict(np.load(ROOT / f"output/survey/{p}_all_nautilus/observations.npz"))
    ref = json.loads((ROOT / f"output/survey/{p}_all_nautilus/config.json").read_text())["offset_reference"]
    r = np.load(RUNS / ROWS.get(p, f"{p}_full") / "rows.npz")
    n = len(r["row"])
    pick = np.sort(np.random.default_rng(1).choice(n, min(len(f["mu"]), n), replace=False))
    if not np.allclose(r["iw"][pick], f["iw"]):
        raise RuntimeError(f"{p}: the rows are not those of the spectra")
    keep = np.ones(o["depth"].size, bool) if MASK is None else np.logical_not((o["wl"] > MASK[0]) & (o["wl"] < MASK[1]))
    if not keep.all():
        for k in ("depth", "sigma", "group", "wl"):
            o[k] = o[k][keep]
        if "correlation" in o:
            o["correlation"] = o["correlation"][np.ix_(keep, keep)]
    w, root = whitener(o, ref)
    ok = np.isfinite(f["mu"]).all(1)
    lp = (np.log(f["iw"]) - r["log_l"][pick])[ok]
    m = f["mu"][ok][:, keep] @ w.T
    g = np.nanmedian(f["add"], 0)[..., keep] @ w.T  # [gas, amount, bin]
    gg = (g**2).sum(-1)

    def lnbayes(y):
        """Ln B of every gas for whitened spectra y [n, bin]."""
        out = []
        for a in y:
            e = a - m
            l0 = lp - 0.5 * (e**2).sum(1)
            z = l0 - logsumexp(l0)
            t = np.tensordot(g, e.T, 1) - 0.5 * gg[..., None]  # [gas, amount, row]
            out.append(logsumexp(t + z, axis=(1, 2)) - np.log(g.shape[1]))
        return np.array(out)

    y = w @ o["depth"]
    l0 = lp - 0.5 * ((y - m) ** 2).sum(1)
    q = np.exp(l0 - logsumexp(l0))
    b = lnbayes(y[None])[0]
    src = rng.choice(q.size, N_FAKE, p=q)
    fk = lnbayes(m[src] + rng.normal(size=(N_FAKE, y.size)))
    real.append(b), fake.append(fk), planets.append(p)
    gases = f["gases"].astype(str)
    top = np.argsort(-b)[:3]
    print(f"{p}: ESS {1 / (q**2).sum():.0f}, best chi2 {((y - m) ** 2).sum(1).min():.0f} for {y.size} bins;", "; ".join(f"{gases[i]} ln B {b[i]:.2f} (fakes as high {(fk[:, i] >= b[i]).mean():.3f}, any gas {(fk.max(1) >= b[i]).mean():.3f})" for i in top), flush=True)  # fmt: skip
real, fake = np.array(real), np.array(fake)  # [planet, gas], [planet, fake, gas]


def total(b):
    """Max over f of sum over planets of ln(1 - f + f B), planets on axis 0."""
    s = np.array(
        [
            np.logaddexp(np.log1p(-v) if v < 1 else -np.inf, np.log(v) + b if v > 0 else np.full(b.shape, -np.inf)).sum(
                0
            )
            for v in F
        ]
    )
    return s.max(0), F[s.argmax(0)]


T, share = total(real)
Tf = total(fake)[0]  # [fake, gas]
print("\nWhole survey, one gas in excess on a share f of the planets")
for i in np.argsort(-T)[:8]:
    print(f"{gases[i]:5s} T {T[i]:.2f} at f {share[i]:.2f}; fakes as high {(Tf[:, i] >= T[i]).mean():.4f}, any gas {(Tf.max(1) >= T[i]).mean():.4f};",
          " ".join(f"{p} {v:.1f}" for p, v in zip(planets, real[:, i]) if abs(v) > 0.3))  # fmt: skip
with (HERE / f"stack{'' if MASK is None else sys.argv[2]}.csv").open("w") as h:
    c = csv.writer(h)
    c.writerow(["planet", *gases])
    c.writerows([[p, *row.round(3)] for p, row in zip(planets, real)])
