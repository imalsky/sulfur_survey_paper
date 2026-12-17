"""Rank a run's highest-likelihood rows by whether every finite-difference point (+-0.5 posterior sd per chemistry
and T-P parameter) stays inside the prior box and out of the hot low-Kzz zone (T100 >= 3700 K with lnKzz < 2).

Usage: pick_inside.py RUN_DIR POST_SUMMARY_JSON N_TOP
"""

import json
import sys
from pathlib import Path

import numpy as np

from retrieval_framework.nautilus_report import tp_curve

run, s, n_top = Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_text()), int(sys.argv[3])
cfgj = json.loads((run / "config.json").read_text())
names, kinds = cfgj["inferred_param_names"], cfgj["inferred_param_kinds"]
lo, hi = np.array(cfgj["inferred_param_prior_lo"]), np.array(cfgj["inferred_param_prior_hi"])
sd = np.array(s["sd"])
d = np.load(run / "nautilus_posterior.npz")
th, ll = np.asarray(d["theta"], float), d["log_l"]
order = np.argsort(-np.where(np.isfinite(ll), ll, -np.inf))[:n_top]
k = names.index("lnKzz")
chem = [j for j, kd in enumerate(kinds) if kd in ("chem", "tp")]
n_ok = 0
for r in order:
    pts = [th[r]]
    for j in chem:
        for sg in (+1, -1):
            p = th[r].copy()
            p[j] += sg * 0.5 * sd[j]
            pts.append(p)
    inside = all(np.all((p >= lo) & (p <= hi)) for p in pts)
    T = np.array([tp_curve(p, names, cfgj, np.array([100.0]))[0] for p in pts])
    zone = int(np.sum((T >= 3700) & (np.array([p[k] for p in pts]) < 2)))
    if inside and zone == 0:
        n_ok += 1
        print(
            f"row {r:7d} logL {ll[r]:9.3f} T100 {T[0]:6.0f} K (points {T.min():.0f}-{T.max():.0f}) "
            f"lnKzz {th[r, k]:+.2f}"
        )
        if n_ok >= 8:
            break
