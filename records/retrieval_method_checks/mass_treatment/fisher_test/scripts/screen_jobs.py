"""Screen a job list: T(100 bar) and lnKzz at every cold point, against the hot low-Kzz zone (T100 >= 3700 K with
lnKzz < 2) where cold solves often hit the step cap.

Usage: screen_jobs.py JOBS_JSON RUN_CONFIG_JSON
"""

import json
import sys

import numpy as np

from retrieval_framework.nautilus_report import tp_curve

spec = json.loads(open(sys.argv[1]).read())
cfgj = json.loads(open(sys.argv[2]).read())
names = spec["names"]
k = names.index("lnKzz")
rows = []
for j in spec["jobs"]:
    c = dict(cfgj, tp_gravity_cgs=float(cfgj["tp_gravity_cgs"]) * float(np.exp(j["dlnM_all"])))
    th = np.asarray(j["theta"])
    T = float(tp_curve(th, names, c, np.array([100.0]))[0])
    rows.append((j["label"], T, th[k], T >= 3700 and th[k] < 2))
T = np.array([r[1] for r in rows])
print(
    f"row {spec['row']} (logL {spec['row_logL']:.3f}): T100 at the reference {T[0]:.0f} K, over the points "
    f"{T.min():.0f}-{T.max():.0f} K; points in the zone: {sum(r[3] for r in rows)} of {len(rows)}; "
    f"lnKzz {min(r[2] for r in rows):+.2f} to {max(r[2] for r in rows):+.2f}"
)
for r in sorted(rows, key=lambda r: -r[1])[:4]:
    print(f"   hottest: {r[0]:26s} T100 {r[1]:6.0f} K lnKzz {r[2]:+.2f}{'  IN ZONE' if r[3] else ''}")
