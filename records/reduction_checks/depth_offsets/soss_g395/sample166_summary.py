"""Bar-weighted effect of the sampled estimator (sample166soss.csv) on the WASP-166b SOSS offset, on the sampled subset."""
import numpy as np
import pandas as pd
import mylib as M
v = M.load("WASP-166b_SOSS", "order1")
s = pd.read_csv(f"{M.DIR}/sample166soss.csv")
k = s.k.to_numpy()
sub = {key: v[key][k] for key in ("e_ours", "e_pub", "d_pub", "d_emcee", "d_lsq")}
dl, dp = s.d_lsq.to_numpy() / M.PPM, s.d_post.to_numpy() / M.PPM
print(f"subset n {len(k)}: production emcee offset {M.bar_offset(sub['d_emcee'], sub):+.1f}; base lsq {M.bar_offset(sub['d_lsq'], sub):+.1f}")
print(f"record orbit + LD free + no clip: lsq {M.bar_offset(dl, sub):+.1f}; posterior median {M.bar_offset(dp, sub):+.1f}")
print("posterior minus lsq (weighted mean, err, median):", M.delta(dp, dl, sub))
print("posterior minus our production emcee (weighted mean, err, median):", M.delta(dp, sub["d_emcee"], sub))
for lo, hi in ((0.8, 1.4), (1.4, 2.0), (2.0, 2.9)):
    m = (s.wave >= lo) & (s.wave < hi)
    print(f"  {lo}-{hi} um: mean shift {s['shift'][m].mean():+.1f} (n {m.sum()})")
