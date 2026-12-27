"""Fixed windows, python fixed.py {narrow|wide} {gone|gone_all}. Hidden-band test of each sulfur gas that the full chemistry makes, on every planet.  python hidden.py   (after gone.py)

A gas's bins are those where taking it out of the model moves the spectrum by at least SHARE of its largest move (median over the fit; the data play no part).
They are hidden, the saved rows are weighted by the other bins alone, and the score is ln p(hidden bins | the rest) with the gas minus without it.
"with" and "without" are each weighted with their own spectra. Also printed: ln B on all bins, and what the model expects the score to be.
"""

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
OFFSET, SHARE, N_FAKE = 600e-6 / np.sqrt(3), 0.3, 500
rng = np.random.default_rng(3)


def root_inverse(c):
    k = np.linalg.cholesky(c)
    return np.linalg.inv(k), k


def ess(l):
    q = np.exp(l - logsumexp(l))
    return 1 / (q**2).sum()


WINDOWS = {"narrow": {"CS2": ((4.45, 4.90), (6.25, 7.0)), "SO2": ((3.93, 4.16), (7.0, 8.0)), "H2S": ((3.50, 3.93),)},
           "wide": {"CS2": ((4.45, 4.90), (6.25, 7.0)), "SO2": ((3.93, 4.16), (7.0, 8.0), (8.4, 9.4)), "H2S": ((3.50, 3.93), (2.5, 2.85))}}  # fmt: skip
WINDOW, ROWS_FROM = WINDOWS[sys.argv[1]], sys.argv[2]
rows, sims = [], {}
for path in sorted((HERE / ROWS_FROM).glob("*.npz")):
    p, z = path.stem, np.load(path)
    f = np.load(HERE / f"out/{p}.npz")
    o = np.load(ROOT / f"output/survey/{p}_all_nautilus/observations.npz")
    ref = json.loads((ROOT / f"output/survey/{p}_all_nautilus/config.json").read_text())["offset_reference"]
    r = np.load(RUNS / ROWS.get(p, f"{p}_full") / "rows.npz")
    pick = np.sort(np.random.default_rng(1).choice(len(r["row"]), len(f["mu"]), replace=False))
    if not np.allclose(r["iw"][pick], f["iw"]):
        raise RuntimeError(f"{p}: the rows are not those of the spectra")
    use = z["use"]
    prior = (np.log(f["iw"]) - r["log_l"][pick])[use]
    g, s, y, wl = o["group"].astype(str), o["sigma"], o["depth"], o["wl"]
    c = s[:, None] * (o["correlation"] if "correlation" in o else np.eye(s.size)) * s
    for q in dict.fromkeys(g):
        if q != ref:
            c = c + OFFSET**2 * np.outer(g == q, g == q)
    full_w, full_k = root_inverse(c)
    mu = f["mu"][use]
    l_all = prior - 0.5 * (((y - mu) @ full_w.T) ** 2).sum(1)
    for gas in ("CS2", "SO2", "H2S"):
        m0 = z[gas]
        ok = np.isfinite(mu).all(1) & np.isfinite(m0).all(1)
        q = np.exp(l_all[ok] - logsumexp(l_all[ok]))
        effect = q @ (mu - m0)[ok]
        hide = np.any([(o["wl_lo"] >= a) & (o["wl_hi"] <= b) for a, b in WINDOW[gas]], 0)
        keep = np.logical_not(hide)
        w, _ = root_inverse(c[np.ix_(keep, keep)])

        def score(yy):
            """The terms of the covariance cancel between the two models."""
            v = []
            for m in (mu[ok], m0[ok]):
                a = prior[ok] - 0.5 * (((yy - m) @ full_w.T) ** 2).sum(1)
                b = prior[ok] - 0.5 * (((yy - m)[:, keep] @ w.T) ** 2).sum(1)
                v += [logsumexp(a) - logsumexp(b), logsumexp(a), ess(a), ess(b)]
            return v[0] - v[4], v[1] - v[5], min(v[2], v[3], v[6], v[7])

        s_hid, s_all, e = score(y)
        src = rng.choice(ok.sum(), N_FAKE, p=q)
        fk = np.array([score(mu[ok][i] + full_k @ rng.normal(size=y.size))[0] for i in src])
        none = np.array([score(m0[ok][i] + full_k @ rng.normal(size=y.size))[0] for i in src])
        sims[gas, p] = (s_hid, fk, none)
        rows.append(
            (
                gas,
                p,
                np.abs(effect).max() * 1e6,
                wl[hide].min(),
                wl[hide].max(),
                hide.sum(),
                s_hid,
                s_all,
                e,
                np.median(fk),
                (none >= s_hid).mean(),
            )
        )
for gas in ("CS2", "SO2", "H2S"):
    print(
        f"\n{gas}: planet, largest effect ppm, hidden bins, score hidden, ln B all, fewest effective rows, score expected if the model is right, share of gas-free fakes as high"
    )
    for k in sorted((x for x in rows if x[0] == gas), key=lambda x: -x[9]):
        print(
            f"  {k[1]:10s} {k[2]:6.0f}  {k[5]:3d} in {k[3]:.2f}-{k[4]:.2f}  {k[6]:7.2f} {k[7]:7.2f}  {k[8]:5.1f}  {k[9]:6.2f}  {k[10]:.3f}"
        )

print(
    "\nSummed over planets: score, its value if the chemistry is right (16, 50, 84 %), highest of 100,000 sums of gas-free fakes, share of them as high"
)
for gas in ("CS2", "SO2", "H2S"):
    order = sorted((p for g, p in sims if g == gas), key=lambda p: -np.median(sims[gas, p][1]))
    for drop in (0, 1, 2, 3):
        use = order[drop:]
        real = sum(sims[gas, p][0] for p in use)
        a, b = (sum(rng.choice(sims[gas, p][k], 100000) for p in use) for k in (1, 2))
        print(
            f"{gas} without {order[:drop]}: {real:.2f}; {np.percentile(a, [16, 50, 84]).round(1)}; {b.max():.2f}; {(b >= real).mean():.5f}; positive on {sum(sims[gas, p][0] > 0 for p in use)} of {len(use)}"
        )
