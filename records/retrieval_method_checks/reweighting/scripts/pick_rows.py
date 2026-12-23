"""Copy posterior rows and their certified chemistry columns out of a survey run directory (read only).

    python3 pick_rows.py RUN_DIR OUT.npz N BETA
    python3 pick_rows.py RUN_DIR OUT.npz ROWS.npy      exactly those rows, with their posterior weights

Rows are drawn with replacement from q proportional to w^BETA over the finite rows (BETA below 1 is wider than the
posterior), so a reweighting to another model keeps support. Saved per unique row: theta, u, log_l, log_w, its
importance weight ``iw`` = count * w / q, the column Y, its composition refs, and the run's parameter names.
"""

import glob
import os
import sys

import numpy as np

MATCH_TOL = 1e-12  # the anchor key is sigmoid(u) of the same row, so a match is exact to rounding

run, out, n = sys.argv[1], sys.argv[2], sys.argv[3]
post = np.load(os.path.join(run, "nautilus_posterior.npz"))
lw, ll = np.asarray(post["log_w"], float), np.asarray(post["log_l"], float)
fin = np.flatnonzero(np.isfinite(lw) & np.isfinite(ll) & (ll > -1e29))
lw = lw - lw[fin].max()
if n.endswith(".npy"):
    rows = np.load(n)
    iw = np.exp(lw[rows])
else:
    beta = float(sys.argv[4])
    q = np.exp(beta * lw[fin])
    q /= q.sum()
    draw = np.random.default_rng(11).choice(len(fin), size=int(n), p=q)
    uniq, count = np.unique(draw, return_counts=True)
    rows = fin[uniq]
    iw = count * np.exp((1.0 - beta) * lw[rows])
u = np.asarray(post["u"], float)[rows]
missing = np.ones(len(rows), bool)
Y = refs = want = None
for p in sorted(glob.glob(os.path.join(run, "anchors", "anchors_*.npz"))):
    with np.load(p) as d:
        z = d["z"]
        if want is None:
            want = 1.0 / (1.0 + np.exp(-u[:, : z.shape[1]]))
        order = np.argsort(z[:, 0])
        k = np.searchsorted(z[order, 0], want[:, 0])
        hit = np.full(len(rows), -1)
        for s in (-1, 0, 1):
            j = order[np.clip(k + s, 0, len(order) - 1)]
            ok = np.abs(z[j] - want).max(axis=1) < MATCH_TOL
            hit[ok] = j[ok]
        new = (hit >= 0) & missing
        if new.any():
            YY, RR = d["Y"], d["refs"]
            if Y is None:
                Y = np.zeros((len(rows),) + YY.shape[1:], YY.dtype)
                refs = np.zeros((len(rows), RR.shape[1]))
            Y[new], refs[new] = YY[hit[new]], RR[hit[new]]
            missing[new] = False
    if not missing.any():
        break
got = np.logical_not(missing)
w = iw / iw.sum()
print(f"{run}: {len(rows)} unique rows, {got.sum()} with a column, effective samples {1.0 / np.sum(w**2):.0f}, "
      f"weight of the rows without one {w[missing].sum():.2e}, Y {Y.shape} {Y.dtype}", flush=True)
np.savez(out, row=rows[got], theta=np.asarray(post["theta"], float)[rows][got], u=u[got], log_l=ll[rows][got],
         log_w=lw[rows][got], iw=iw[got], Y=Y[got], refs=refs[got], names=np.asarray(post["param_names"]).astype(str))
