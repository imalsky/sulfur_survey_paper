"""Each group's offset in every run with spectra: conditional mean over the rows, its spread, and how near the +-600 ppm edge."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
for p in sorted((HERE / "runs").glob("*/spectra.npz")):
    run = p.parent
    if not (run / "rows.npz").exists():
        continue
    s, r, o = np.load(p), np.load(run / "rows.npz"), np.load(run / "observations.npz")
    n = len(s["mu"])
    ref, w0 = json.loads((run / "config.nas.json").read_text())["offset_reference"], r["iw"][:n] / r["iw"][:n].sum()
    g, out = o["group"].astype(str), []
    for k in dict.fromkeys(g):
        q = g == k
        w = 1 / o["sigma"][q] ** 2
        if k == ref:
            continue
        a, sd = ((o["depth"][q] - s["mu"][:, q]) * w).sum(1) / w.sum(), w.sum() ** -0.5
        m = w0 @ a
        tot = np.sqrt(w0 @ (a - m) ** 2 + sd**2)
        out.append(f"{k} {1e6 * m:+.0f}+-{1e6 * tot:.0f} (P beyond 500: {w0[np.abs(a) > 5e-4].sum():.2f})")
    chi = w0 @ (((o["depth"] - s["mu"]) / o["sigma"]) ** 2).sum(1)
    print(f"{run.name:42s} ref {ref}: " + ", ".join(out))
