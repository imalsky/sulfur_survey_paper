"""Harness check: the least-squares copy of production against production's Powell start and emcee medians,
and compare.json's bar recomputed from the production files.

usage: python harness.py   (writes harness.csv; prints the checks)
"""

import json

import numpy as np

from w107lib import HERE, VISIT, bar, load, production, reference, run

data = load()
prod = production()
ref = reference()
b = bar(prod.depth, prod.err, ref.depth, ref.err, prod.wave)
cj = json.loads((VISIT / "compare.json").read_text())["groups"]["mirimage"]
print(
    f"bar from production files: median {b['median']:.6f} (compare.json {cj['median_abs_resid_sigma']:.6f}), "
    f"frac2 {b['frac2']:.4f}, ratio {b['ratio']:.4f}, offset {b['offset_ppm']:.2f} ({cj['offset_ppm']:.2f}), "
    f"slope {b['slope_ppm_um']:.3f} ({b['slope_sig']:.3f})"
)
c = run(data)
c["prod_depth_ppm"] = prod.depth * 1e6
c["prod_err_ppm"] = prod.err * 1e6
c["lsq_depth_ppm"] = c.depth * 1e6
c["lsq_err_ppm"] = c.err * 1e6
c["powell_depth_ppm"] = prod.rp_lsq**2 * 1e6
c["prod_r1"], c["prod_r1_16"], c["prod_r1_84"], c["powell_r1"] = prod.r1, prod.r1_16, prod.r1_84, prod.r1_lsq
c["wave"] = prod.wave
c["resid_prod"] = b["resid"]
c.to_csv(HERE / "harness.csv", index=False, float_format="%.6g")
d_pw = c.lsq_depth_ppm - c.powell_depth_ppm
d_em = c.lsq_depth_ppm - c.prod_depth_ppm
print(f"LSQ minus production Powell start: rms {d_pw.std():.2f} mean {d_pw.mean():.2f} max|{d_pw.abs().max():.2f}| ppm")
print(f"LSQ minus production emcee median: rms {d_em.std():.2f} mean {d_em.mean():.2f} max|{d_em.abs().max():.2f}| ppm")
print(
    f"LSQ error / emcee error: median {np.median(c.err / prod.err):.3f}, range "
    f"{(c.err / prod.err).min():.3f}-{(c.err / prod.err).max():.3f}"
)
bl = bar(c.depth, c.err, ref.depth, ref.err, prod.wave)
print(
    f"bar of the LSQ copy (own errors): median {bl['median']:.3f} frac2 {bl['frac2']:.3f} ratio {bl['ratio']:.3f} "
    f"offset {bl['offset_ppm']:.1f} slope {bl['slope_ppm_um']:.2f} ({bl['slope_sig']:.2f})"
)
print("r1 per channel (emcee median [16,84]; LSQ):")
for _, r in c.iterrows():
    print(
        f"  ch{int(r.ch):02d} {r.wave:6.3f} um  r1 {r.prod_r1:6.1f} [{r.prod_r1_16:5.1f},{r.prod_r1_84:5.1f}]  "
        f"lsq {r.r1:6.1f}  dDepth(lsq-emcee) {r.lsq_depth_ppm - r.prod_depth_ppm:7.1f}  resid {r.resid_prod:6.2f}"
    )
print(
    f"channels with emcee r1 84th percentile above 95 per day: {int(np.sum(prod.r1_84 > 95))}; "
    f"LSQ r1 at 100: {int(np.sum(c.r1 > 99.9))}, at 5: {int(np.sum(c.r1 < 5.01))}"
)
