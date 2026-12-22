"""A stand-in posterior for a run that has not converged: its points weighted by volume times L^b, b set for N_EFF.

    python temper.py PARTIAL_DIR OUT_DIR N_EFF      wider than the posterior, so a shift in its own sigma is only a guide
"""
import os
import sys

import numpy as np
from scipy.special import logsumexp

src, out, target = sys.argv[1], sys.argv[2], float(sys.argv[3])
p = dict(np.load(os.path.join(src, "nautilus_posterior.npz")))
ok = np.isfinite(p["log_l"]) & (p["log_l"] > -1e29)  # a rejected draw keeps weight 0
p = {k: v[ok] if len(v) == len(ok) else v for k, v in p.items() if k != "partial"}
lv, ll = p["log_w"] - p["log_l"], p["log_l"]


def weights(b):
    lw = lv + b * ll
    lw = lw - logsumexp(lw)
    return lw, 1 / np.exp(2 * lw).sum()


grid = np.geomspace(1, 1e-4, 200)
b = next(b for b in grid if weights(b)[1] >= target)
lw, n = weights(b)
w = np.exp(lw)
print(os.path.basename(src), f"b {b:.3g} n_eff {n:.0f}; ln L max {ll.max():.1f}, weighted mean {w @ ll:.1f}")
os.makedirs(out, exist_ok=True)
p["log_w"] = lw
np.savez(os.path.join(out, "nautilus_posterior.npz"), **p)
if not os.path.exists(os.path.join(out, "anchors")):
    os.symlink(os.path.realpath(os.path.join(src, "anchors")), os.path.join(out, "anchors"))
