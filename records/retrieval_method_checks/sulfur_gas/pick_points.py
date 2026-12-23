"""Copy every certified point of a finished survey run, with its chemistry column in float32 (the run is only read).

    python3 pick_points.py RUN_DIR OUT.npz

log_v = log_w - log_l is the point's prior volume in the run's importance sampling, so any other likelihood on the same
prior has Z = sum exp(log_v) L.
"""
import glob
import os
import sys

import numpy as np

run, out = sys.argv[1:3]
post = np.load(os.path.join(run, "nautilus_posterior.npz"))
lw, ll, u = (np.asarray(post[k], float) for k in ("log_w", "log_l", "u"))
rows = np.flatnonzero(np.isfinite(lw) & (ll > -1e29))
key = Y = refs = None
hit = np.zeros(len(rows), bool)
for p in sorted(glob.glob(os.path.join(run, "anchors", "anchors_*.npz"))):
    with np.load(p) as d:
        z, YY, RR = d["z"], d["Y"], d["refs"]
    if key is None:
        key = 1.0 / (1.0 + np.exp(-u[rows][:, : z.shape[1]]))
        order = np.argsort(key[:, 0])
        Y, refs = np.zeros((len(rows), *YY.shape[1:]), np.float32), np.zeros((len(rows), RR.shape[1]))
    k = np.searchsorted(key[order, 0], z[:, 0])
    for s in (-1, 0, 1):
        j = order[np.clip(k + s, 0, len(order) - 1)]
        ok = np.abs(z - key[j]).max(1) < 1e-12
        Y[j[ok]], refs[j[ok]], hit[j[ok]] = YY[ok], RR[ok], True
w = np.exp(lw[rows] - lw[rows].max())
print(run, len(ll), "points", len(rows), "finite", hit.sum(), "with a column; posterior weight without one", w[np.logical_not(hit)].sum() / w.sum(), flush=True)
np.savez(out, row=rows[hit], theta=np.asarray(post["theta"], float)[rows][hit], u=u[rows][hit], log_l=ll[rows][hit], log_v=(lw - ll)[rows][hit],
         Y=Y[hit], refs=refs[hit], names=np.asarray(post["param_names"]).astype(str), nuisance=np.asarray(post["nuisance"])[rows][hit])
