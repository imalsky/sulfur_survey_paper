"""Split the linear response to the mass moved everywhere into its RT, T-P and chemistry parts.

The Guillot profile depends on kappa / g only, so its gravity part equals a log10kappa step of -dlnM / ln 10.
J_chem = J_all - J_rt - J_tp with J_tp = -J_log10kappa / ln 10. Per +1 sigma, linear, from the smallest certified
central differences.

Usage: decompose_b.py JOBS_JSON OUT_DIR OBS_NPZ
"""

import json
import sys
from pathlib import Path

import numpy as np

spec = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])
with np.load(sys.argv[3]) as z:
    sigma, wl = z["sigma"], z["wl"]
sig_m = spec["lnM_sigma"]
by = {}
for j in spec["jobs"][1:]:
    r = np.load(out / f"job_{j['id']:03d}.npz")
    if bool(r["ok"]) and "param" in j:
        by[(j["param"], round(j["delta"], 12))] = r["mu"]
rt = np.load(out / "rt_000.npz")
for p, d, m in zip(rt["params"], rt["deltas"], rt["mu"]):
    by[(str(p), round(float(d), 12))] = m


def central(p):
    """Central difference of parameter p at the smallest certified step; returns it and the step."""
    hs = sorted({abs(d) for (q, d) in by if q == p and (q, round(-d, 12)) in by and d != 0})
    h = hs[0]
    return (by[(p, round(h, 12))] - by[(p, round(-h, 12))]) / (2 * h), h


J_all, h_all = central("lnM_all")
J_rt, h_rt = central("lnM_rt")
J_k, h_k = central("log10kappa")
J_tp = -J_k / np.log(10.0)
J_chem = J_all - J_rt - J_tp
print(f"steps: lnM_all {h_all:.4f}, lnM_rt {h_rt:.4f}, log10kappa {h_k:.4f}")
bands = {"CO2 4.20-4.45": (4.20, 4.45), "SO2 3.95-4.15": (3.95, 4.15), "H2O 1.3-1.5": (1.3, 1.5)}
for name, J in (("all", J_all), ("RT", J_rt), ("T-P", J_tp), ("chemistry", J_chem)):
    d = J * sig_m
    s = f"{name:10s} per +1 sigma: chi2 {np.sum((d / sigma) ** 2):7.2f}"
    for b, (a, c) in bands.items():
        m = (wl >= a) & (wl <= c)
        s += f"  {b} {d[m].mean() * 1e6:+7.1f} ppm"
    print(s)
