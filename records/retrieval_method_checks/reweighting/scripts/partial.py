"""A posterior file from a copied nautilus checkpoint: the estimate as it stands, before the run is finished.

    python partial.py CHECKPOINT.hdf5 RUN_DIR OUT_DIR

nautilus's own estimate (Sampler.posterior): a point's weight is its shell's volume over the shell's points, times its
likelihood. While the run explores, the points inside its newest bound wait in log_l_t and are in no shell: the estimate
then lacks the peak, and the line printed says by how much. Links the run's anchors so pick_rows.py can read OUT_DIR as a run. theta is left as u: spectra.py fills it.
"""
import os
import sys

import h5py
import numpy as np
from scipy.special import logit, logsumexp

ck, run, out = sys.argv[1:]
os.makedirs(out, exist_ok=True)
with h5py.File(ck, "r") as h:
    g = h["sampler"]
    a = g.attrs
    n = len(a["shell_n"])
    first = a["shell_end_exp"] if a["_discard_exploration"] and a["explored"] else np.zeros(n, int)  # as nautilus does
    pts = np.concatenate([g[f"points_{i}"][first[i] :] for i in range(n)])
    ll = np.concatenate([g[f"log_l_{i}"][first[i] :] for i in range(n)])
    lv = np.repeat(a["shell_log_v"] - np.log(np.maximum(a["shell_n"], 1)), a["shell_n"])
    print(os.path.basename(run), "explored", bool(a["explored"]), "calls", int(a["n_like"]), "shells", n, end=" ")
    waiting = 0.0 if a["explored"] or not len(g["log_l_t"]) else max(0.0, float(g["log_l_t"][()].max()) - float(ll.max()))
lw = lv + ll
lw -= logsumexp(lw)
w = np.exp(lw)
print(f"n_eff {1 / (w**2).sum():.0f}, max log L {ll.max():.1f}, waiting points above it by {waiting:.1f}")
u = logit(np.clip(pts, 1e-300, 1 - 1e-16))
np.savez(os.path.join(out, "nautilus_posterior.npz"), u=u, theta=u, log_w=lw, log_l=ll, param_names=np.array([f"p{i}" for i in range(u.shape[1])]), partial=True)
if not os.path.exists(os.path.join(out, "anchors")):
    os.symlink(os.path.join(run, "anchors"), os.path.join(out, "anchors"))
