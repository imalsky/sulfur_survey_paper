"""A common 4.05 um bump by instrument: one SO2 template (ppm at its peak) fitted to each planet's residual from its best no-SO2 rows, offsets and row scatter included."""

import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

ROOT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
H = ROOT / "scratch/excess"
RUNS = ROOT / "scratch/survey_checks/runs"
ROWS = {"hatp12b": "hatp12b_all_nautilus_partial", "hd189733b": "hd189733b_wide"}
res = []
for path in sorted((H / "gone_all").glob("*.npz")):
    p, z = path.stem, np.load(path)
    f = np.load(H / f"out/{p}.npz")
    o = np.load(ROOT / f"output/survey/{p}_all_nautilus/observations.npz")
    r = np.load(RUNS / ROWS.get(p, f"{p}_full") / "rows.npz")
    pick = np.sort(np.random.default_rng(1).choice(len(r["row"]), len(f["mu"]), replace=False))
    use = z["use"]
    prior = (np.log(f["iw"]) - r["log_l"][pick])[use]
    g, s, y, wl = o["group"].astype(str), o["sigma"], o["depth"], o["wl"]
    c = s[:, None] * (o["correlation"] if "correlation" in o else np.eye(s.size)) * s
    for q in dict.fromkeys(g):
        c = c + (600e-6 / 3**0.5) ** 2 * np.outer(g == q, g == q)
    mu, m0 = f["mu"][use], z["SO2"]
    ok = np.isfinite(mu).all(1) & np.isfinite(m0).all(1)
    mu, m0, prior = mu[ok], m0[ok], prior[ok]
    e = np.mean(mu - m0, 0)
    t = np.where((wl > 3.8) & (wl < 4.3), e / e[(wl > 3.9) & (wl < 4.2)].max(), 0)  # shape, peak 1
    hide = (o["wl_lo"] >= 3.93) & (o["wl_hi"] <= 4.16)
    k = np.logical_not(hide)
    w = np.linalg.inv(np.linalg.cholesky(c[np.ix_(k, k)]))
    l = prior - 0.5 * (((y - m0)[:, k] @ w.T) ** 2).sum(1)
    q = np.exp(l - logsumexp(l))
    m = q @ m0
    v = (m0 - m).T @ (q[:, None] * (m0 - m))
    ci = np.linalg.inv(c + v)
    var = 1 / (t @ ci @ t)
    a = var * (t @ ci @ (y - m))
    det = g[np.argmin(abs(wl - 4.05))]
    pred = q @ (mu - m0)[:, (wl > 3.9) & (wl < 4.2)].max(1)
    res.append((p, det, a * 1e6, var**0.5 * 1e6, pred * 1e6))
    print(f"{p:10s} {det:6s} bump {a * 1e6:5.0f} +- {var**0.5 * 1e6:3.0f} ppm; chemistry predicts {pred * 1e6:4.0f}")
for name, keep in (
    ("NRS2", lambda x: x[1] == "NRS2"),
    ("NIRCam", lambda x: x[1] == "F444W"),
    ("other", lambda x: x[1] not in ("NRS2", "F444W")),
    ("all", lambda x: True),
):
    q = [x for x in res if keep(x) and x[0] not in ("hatp26b", "wasp166b")]
    if q:
        a, s = np.array([x[2] for x in q]), np.array([x[3] for x in q])
        m = (a / s**2).sum() / (1 / s**2).sum()
        print(
            f"{name}: {m:.0f} +- {(1 / s**2).sum() ** -0.5:.0f} ppm from {len(q)}, chi2 {(((a - m) / s) ** 2).sum():.1f}"
        )
