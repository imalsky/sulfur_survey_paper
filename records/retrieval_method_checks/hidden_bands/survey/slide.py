"""Is the summed SO2 score special to SO2's own wavelength?  python slide.py {gone|gone_all}

The SO2 feature of every row (3.8-4.3 um) is moved by d um, its hidden window (3.93-4.16 um) with it, and scored as in fixed.py: at d = 0 the full model against the
model without SO2, elsewhere the full model plus a moved copy against the full model. The other wavelengths show what the data's own flaws can do.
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
OFFSET, WINDOW, SPAN = 600e-6 / np.sqrt(3), (3.93, 4.16), (3.75, 4.35)
STRONG = ("wasp107b", "hatp26b", "wasp39b")
D = np.round(np.arange(-1.1, 0.96, 0.05), 2)


def winv(c):
    return np.linalg.inv(np.linalg.cholesky(c))


table = {}
for path in sorted((HERE / sys.argv[1]).glob("*.npz")):
    p, z = path.stem, np.load(path)
    f = np.load(HERE / f"out/{p}.npz")
    o = np.load(ROOT / f"output/survey/{p}_all_nautilus/observations.npz")
    ref = json.loads((ROOT / f"output/survey/{p}_all_nautilus/config.json").read_text())["offset_reference"]
    r = np.load(RUNS / ROWS.get(p, f"{p}_full") / "rows.npz")
    pick = np.sort(np.random.default_rng(1).choice(len(r["row"]), len(f["mu"]), replace=False))
    use = z["use"]
    prior = (np.log(f["iw"]) - r["log_l"][pick])[use]
    g, s, y, wl = o["group"].astype(str), o["sigma"], o["depth"], o["wl"]
    c = s[:, None] * (o["correlation"] if "correlation" in o else np.eye(s.size)) * s
    for q in dict.fromkeys(g):
        if q != ref:
            c = c + OFFSET**2 * np.outer(g == q, g == q)
    mu, m0 = f["mu"][use], z["SO2"]
    ok = np.isfinite(mu).all(1) & np.isfinite(m0).all(1)
    mu, m0, prior = mu[ok], m0[ok], prior[ok]
    near = (wl > 2.4) & (wl < 5.2)
    order = np.flatnonzero(near)[np.argsort(wl[near])]
    inside = order[(wl[order] > SPAN[0]) & (wl[order] < SPAN[1])]
    full = winv(c)
    lf = lambda m: prior - 0.5 * (((y - m) @ full.T) ** 2).sum(1)
    out = []
    for d in D:
        hide = near & (o["wl_lo"] >= WINDOW[0] + d) & (o["wl_hi"] <= WINDOW[1] + d)
        if hide.sum() < 3:
            out.append(np.nan)
            continue
        if d == 0:
            a, b = mu, m0
        else:
            e = (mu - m0)[:, inside]
            t = np.zeros_like(mu)
            t[:, near] = np.array([np.interp(wl[near] - d, wl[inside], row, left=0, right=0) for row in e])
            a, b = mu + t, mu
        k = np.logical_not(hide)
        w = winv(c[np.ix_(k, k)])
        lk = lambda m: prior - 0.5 * (((y - m)[:, k] @ w.T) ** 2).sum(1)
        out.append((logsumexp(lf(a)) - logsumexp(lk(a))) - (logsumexp(lf(b)) - logsumexp(lk(b))))
    table[p] = np.array(out)
    print(
        f"{p:10s} at SO2 {out[int(np.flatnonzero(D == 0)[0])]:6.2f}; elsewhere highest {np.nanmax(np.where(abs(D) > 0.2, out, np.nan)):6.2f}, median {np.nanmedian(np.where(abs(D) > 0.2, out, np.nan)):6.2f}",
        flush=True,
    )
weak = np.array([v for p, v in table.items() if p not in STRONG])
print("\nshift um, centre um, sum over", len(weak), "planets without a strong SO2 band (planets with a score)")
for d, v in zip(D, weak.T):
    print(f"{d:6.2f} {4.045 + d:5.2f} {np.nansum(v):7.2f} ({np.isfinite(v).sum()})")
np.savez(HERE / f"slide_{sys.argv[1]}.npz", shift=D, planets=list(table), score=np.array(list(table.values())))
