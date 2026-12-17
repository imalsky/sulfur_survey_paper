"""List cold-verified posterior rows (a cold_rows.npz batch) by log L with T(100 bar), lnKzz and step count.

Usage: pick_ref.py COLD_ROWS_NPZ RUN_CONFIG_JSON
"""

import json
import sys

import numpy as np

from retrieval_framework.nautilus_report import tp_curve

d = np.load(sys.argv[1])
cfgj = json.loads(open(sys.argv[2]).read())
names = [str(n) for n in d["param_names"]]
b0 = d["block"] == 0
idx, lr, lc, acc, th = d["idx"][b0], d["log_l_run"][b0], d["log_l_cold"][b0], d["accept"][b0], d["theta"][b0]
ok = np.isfinite(lc) & (np.abs(lc - lr) < 0.05)
T100 = np.array([tp_curve(t, names, cfgj, np.array([100.0]))[0] for t in th])
o = np.argsort(-np.where(ok, lr, -np.inf))[:25]
k = names.index("lnKzz")
for i in o:
    zone = "hot-lowKzz" if (T100[i] >= 3700 and th[i, k] < 2) else "-"
    print(
        f"row {idx[i]:7d} logL run {lr[i]:9.3f} cold {lc[i]:9.3f} acc {acc[i]:5d} lnKzz {th[i, k]:+6.2f} "
        f"T100 {T100[i]:6.0f} K {zone}"
    )
