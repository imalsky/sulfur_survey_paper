"""WASP-39b NIRISS SOSS order 1 near 0.98 um: the depth dip in ours and in Carter et al. 2024."""
import csv
from pathlib import Path
import numpy as np

P = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
T = P / "data/inhouse_reductions/WASP-39b_SOSS"
rows = list(csv.DictReader(open(T / "spectrum/SOSS_ORDER1_R100.csv")))
w = np.array([float(r["wave"]) for r in rows]); k = np.array([float(r["rp/rs"]) for r in rows])
e = np.array([(float(r["rp/rs_err_low"]) + float(r["rp/rs_err_hih"])) / 2 for r in rows])
d, s = k**2 * 1e6, 2 * k * e * 1e6
near = (w > 0.93) & (w < 1.04); core = (w > 0.970) & (w < 0.992)
fit = near & np.logical_not(core)
c = np.polyfit(w[fit] - 0.98, d[fit], 1, w=1 / s[fit])
print("ours, R = 100 (line through 0.93-1.04 um without 0.970-0.992)")
for i in np.where(near)[0]:
    r = d[i] - np.polyval(c, w[i] - 0.98)
    print(f"  {w[i]:.4f} um {d[i]:7.0f} +- {s[i]:3.0f}  minus line {r:+5.0f} = {r / s[i]:+.1f} sigma")
q = list(csv.reader(open(P / "records/published_spectra/pass_bar_references/WASP-39b/SOSS_order1_Carter.csv")))
print(q[0])
for r in q[1:]:
    if any(0.95 < float(x) < 1.02 for x in r[:3] if x): print("  ", r)
