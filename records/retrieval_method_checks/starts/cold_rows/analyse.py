"""Read the cold-rows batch: which spot-check rows fail cold, and what lower Tint does to the same rows.

Usage (from the vulcan-retrieval root): python scratch/cold_rows/analyse.py
"""

from pathlib import Path

import numpy as np

HERE = Path("scratch/cold_rows")
d = np.load(HERE / "cold_rows.npz")
names = [str(n) for n in d["param_names"]]
th, block, lc, lr, acc, code = d["theta"], d["block"], d["log_l_cold"], d["log_l_run"], d["accept"], d["reject_code"]
col = {n: th[:, names.index(n)] for n in names}
ok = np.isfinite(lc)
b0 = block == 0
n = int(b0.sum())
labels = ["run", "175", "150", "125", "100"]
print("reject_code: -1 kept, 0 T-P out, 1 at the step cap, 2 stalled, 3 other")
for k, lab in enumerate(labels):
    m = block == k
    dl = (lc - lr)[m & ok]
    print(
        f"Tint {lab:>3}: certified {int(ok[m].sum()):3d}/{n}  "
        f"codes {dict(zip(*np.unique(code[m], return_counts=True)))}  "
        f"L_cold-L_run median {np.median(dl):+.3f} mean {dl.mean():+.3f} "
        f"p5 {np.percentile(dl, 5):+.2f} p95 {np.percentile(dl, 95):+.2f}"
    )

print("\nunshifted block, by lnKzz and Tint of the row: lost / rows")
lnk, tint, so = col["lnKzz"][b0], col["Tint"][b0], col["s_o"][b0]
kept = ok[b0]
lost = np.logical_not(kept)
for lo, hi in ((-4.7, -1), (-1, 2), (2, 7)):
    m = (lnk >= lo) & (lnk < hi)
    print(f"  lnKzz [{lo},{hi}): {int(lost[m].sum())}/{int(m.sum())}")
for lo, hi in ((200, 210), (210, 225), (225, 250), (250, 700)):
    m = (tint >= lo) & (tint < hi)
    print(f"  Tint [{lo},{hi}): {int(lost[m].sum())}/{int(m.sum())}")
print(
    f"  accepted steps of lost rows: median {np.median(acc[b0][lost]):.0f}; "
    f"of kept rows: median {np.median(acc[b0][kept]):.0f}"
)
print(
    f"  s_o of lost rows: median {np.median(so[lost]):+.3f}; of kept rows: {np.median(so[kept]):+.3f}; "
    f"all: {np.median(so):+.3f}"
)


def wq(x, w, q):
    """Return the weighted quantiles q of x with weights w."""
    o = np.argsort(x)
    c = np.cumsum(w[o]) / w.sum()
    return np.interp(q, c, x[o])


# The check's own statistic, with the 200 rows' standard deviation in place of the posterior's.
print("\nshift of s_o quantiles (sigma of the 200 rows) over the rows certified cold:")
base = col["s_o"][b0]
sd = base.std()
one = np.ones(len(base))
for k, lab in enumerate(labels):
    m = (block == k) & ok
    x = col["s_o"][m]
    dl = (lc - lr)[m]
    w = np.exp(dl - dl.max())
    s = [(wq(x, w, q) - wq(x, np.ones(len(x)), q)) / sd for q in (0.16, 0.5, 0.84)]
    s_un = [(wq(x, np.ones(len(x)), q) - wq(base, one, q)) / sd for q in (0.16, 0.5, 0.84)]
    print(
        f"  Tint {lab:>3}: reweighted against unweighted q16/50/84 {s[0]:+.2f} {s[1]:+.2f} {s[2]:+.2f} | "
        f"from the lost rows alone "
        f"{s_un[0]:+.2f} {s_un[1]:+.2f} {s_un[2]:+.2f} | effective rows {w.sum() ** 2 / (w**2).sum():.0f} of {len(x)}"
    )

print("\nsame row at lower Tint against its own cold solve at the run's Tint (rows certified in both):")
for k, lab in enumerate(labels[1:], start=1):
    m = block == k
    both = kept & ok[m]
    dl = lc[m][both] - lc[b0][both]
    rescued = lost & ok[m]
    dl_res = lc[m][rescued] - lr[b0][rescued]
    print(
        f"  Tint {lab}: n {int(both.sum())} dL median {np.median(dl):+.3f} mean {dl.mean():+.3f} "
        f"min {dl.min():+.2f} max {dl.max():+.2f} | "
        f"lost at the run's Tint, certified here {int(rescued.sum())}/{int(lost.sum())}, "
        f"their L - L_run median {np.median(dl_res):+.3f}"
    )
