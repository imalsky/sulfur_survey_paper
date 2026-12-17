"""Band means and chi-square of every mass step against the reference: linearity and branch jumps.

Usage: mass_scan.py JOBS_JSON OUT_DIR OBS_NPZ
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
bands = {"CO2": (4.20, 4.45), "SO2": (3.95, 4.15), "H2O_1.4": (1.3, 1.5)}
r0 = np.load(out / "job_000.npz")
rows = []
for j in spec["jobs"]:
    if j.get("param") != "lnM_all":
        continue
    r = np.load(out / f"job_{j['id']:03d}.npz")
    d = r["mu"] - r0["mu"]
    s = (
        f"lnM_all {j['delta'] / sig_m:+.3f} sigma: certified {bool(r['ok'])} acc {int(r['acc']):5d} "
        f"logL {float(r['logL']):9.3f}"
    )
    s += f" dchi2 {np.sum((d / sigma) ** 2):8.2f}"
    for b, (a, c) in bands.items():
        m = (wl >= a) & (wl <= c)
        if m.any():
            s += f"  {b} {d[m].mean() * 1e6:+7.1f} ppm"
    rows.append((j["delta"], s))
rt = np.load(out / "rt_000.npz")
for p, dl, mu in zip(rt["params"], rt["deltas"], rt["mu"]):
    if str(p) != "lnM_rt":
        continue
    d = mu - rt["mu0"]
    s = f"lnM_rt  {dl / sig_m:+.3f} sigma: (RT only)                          dchi2 {np.sum((d / sigma) ** 2):8.2f}"
    for b, (a, c) in bands.items():
        m = (wl >= a) & (wl <= c)
        if m.any():
            s += f"  {b} {d[m].mean() * 1e6:+7.1f} ppm"
    rows.append((dl + 10, s))
for _, s in sorted(rows):
    print(s)
