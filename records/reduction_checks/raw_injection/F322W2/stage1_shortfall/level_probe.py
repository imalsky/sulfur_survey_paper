"""Slope of the per-group off-trace median against the off-trace median of the slopes, and what it does to the ratio.

usage: level_probe.py STEP   (a dump tag, e.g. 06_linearity); uses orig, inj and ideal dumps, unmasked.
"""

import sys
import numpy as np

sys.argv = [
    sys.argv[0],
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work",
    "inj",
] + sys.argv[1:]
step = sys.argv[3]
exec(
    open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/analyze.py")
    .read()
    .split("names = sorted")[0]
    .replace("_r0 = np.load", "_r0 = 0 and np.load")
    .replace("_r1 = np.load", "_r1 = 0 and np.load")
    .replace("GOOD = np.isfinite(_r0) & np.isfinite(_r1)", "GOOD = None")
    .split('print("pixels without')[0]
)
D = W
tt = np.arange(4) - 1.5


def slope(x):
    return np.tensordot(x.astype(np.float64), tt, axes=([1], [0])) / np.sum(tt**2)


O = np.asarray(np.load(D / "orig/dump" / f"{step}_sci.npy", mmap_mode="r")[use])
out = {}
for v in ("inj", "ideal"):
    p = D / v / "dump" / f"{step}_sci.npy"
    if p.exists():
        out[v] = np.asarray(np.load(p, mmap_mode="r")[use])
A = B = 0.0
got = {v: 0.0 for v in out}
dlev = []
for j, c in enumerate(col):
    o = O[:, :, :, c].astype(np.float64)  # [nu, ng, ny]
    lev_g = np.median(o[:, :, ref[j]], axis=2)  # [nu, ng] as the tool
    s = slope(o)  # [nu, ny]
    lev_s = np.median(s[:, ref[j]], axis=1)  # [nu] as the compare on rates
    sl_lev = slope(lev_g[:, :, None])[:, 0]
    dlev.append(np.mean(sl_lev - lev_s))
    A += np.sum((fu[:, j] - 1) * np.sum(s[:, inj[j]] - sl_lev[:, None], axis=1))
    B += np.sum((fu[:, j] - 1) * np.sum(s[:, inj[j]] - lev_s[:, None], axis=1))
    for v, x in out.items():
        got[v] += np.sum(slope(x[:, :, :, c].astype(np.float64))[:, inj[j]] - s[:, inj[j]])
dlev = np.array(dlev)
print(
    f"{step}: slope of per-group median minus median of slopes, per group step: mean {dlev.mean():.4f} "
    f"median {np.median(dlev):.4f} (DN per group interval); tool-level intent / rate-level intent A/B = {A / B:.6f}"
)
for v in got:
    print(f"  {v}: got/B (rate-level intent, the compare) {got[v] / B:.6f}; got/A (tool-level intent) {got[v] / A:.6f}")
