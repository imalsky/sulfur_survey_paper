"""One white-light emcee chain: per-parameter chain/tau (the driver's estimator, emcee integrated_time with tol=0),
stranded walkers (walker median beyond 5 robust sigma of the ensemble in any parameter, as stuck.py), r1 ridge
walkers (most of the chain at r1 < 15 per day), and the same chain/tau and medians with the stranded walkers dropped.

usage: hd189_ttv_chain.py NWALKERS NKEPT SAMPLES_H5
"""

import sys

import emcee
import h5py
import numpy as np

nw, nk, fn = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
with h5py.File(fn) as f:
    keys = [k for k in f if k != "sample"]
    flat = np.stack([np.asarray(f[k][:], float) for k in keys], 1)
ch = flat.reshape(nk, nw, -1)  # emcee's flat chain: step by step, walkers within a step
med = np.median(flat, 0)
rs = 0.5 * (np.percentile(flat, 84, 0) - np.percentile(flat, 16, 0))
z = np.abs(np.median(ch, 0) - med) / rs
far = np.flatnonzero(z.max(1) > 5)
keep = np.setdiff1d(np.arange(nw), far)
tau_all = emcee.autocorr.integrated_time(ch, tol=0)
tau_keep = emcee.autocorr.integrated_time(ch[:, keep], tol=0)
sub = ch[:, keep].reshape(-1, len(keys))
print(
    f"{fn}\n{nw} walkers x {nk} kept steps; driver chain/tau {nk / tau_all.max():.2f} (all walkers), "
    f"{nk / tau_keep.max():.2f} ({len(keep)} walkers, stranded dropped)"
)
print(f"stranded walkers (> 5 robust sigma): {len(far)} {far.tolist()}")
for w in far:
    j = int(np.argmax(z[w]))
    print(f"   walker {w}: worst {keys[j]} z = {z[w, j]:.1f}")
if "r1" in keys:
    r1 = ch[:, :, keys.index("r1")]
    low = (r1 < 15).mean(0)
    print(
        f"r1 ridge: walkers > 50 % of the chain at r1 < 15: {int((low > 0.5).sum())}; share of samples at r1 < 15 by "
        f"eighth: {[round(float((r1[i * nk // 8 : (i + 1) * nk // 8] < 15).mean()), 3) for i in range(8)]}"
    )
print(
    f"{'param':13s} {'cot all':>8s} {'tau all':>8s} {'cot kept':>9s} {'tau kept':>9s} {'median':>12s} {'sigma':>10s} "
    f"{'shift/sig':>9s}"
)
for j, k in enumerate(keys):
    shift = (np.median(sub[:, j]) - med[j]) / rs[j]
    print(
        f"{k:13s} {nk / tau_all[j]:8.1f} {tau_all[j]:8.0f} {nk / tau_keep[j]:9.1f} {tau_keep[j]:9.0f} "
        f"{med[j]:12.6g} {rs[j]:10.3g} {shift:+9.3f}"
    )
