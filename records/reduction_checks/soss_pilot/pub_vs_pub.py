"""Context check: Feinstein et al. 2023 averaged onto the CM24 bins, compared with CM24 by the same bar.

usage: pub_vs_pub.py ORDER
A Feinstein bin counts toward a CM24 bin when its centre lies inside it; the average is inverse-variance weighted.
The Feinstein edges are inferred and its bins are correlated with nothing here, so this is approximate context only.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
o = int(sys.argv[1])
c = pd.read_csv(HERE / "published" / f"w39b_cm24_o{o}.csv")
f = pd.read_csv(HERE / "published" / f"w39b_f23_o{o}.csv")
fc = 0.5 * (f.wave_low + f.wave_hig)
d, e, keep = [], [], []
for i, (lo, hi) in enumerate(zip(c.wave_low, c.wave_hig)):
    s = (fc >= lo) & (fc < hi)
    if s.sum():
        w = 1 / f.err_ppm[s] ** 2
        d.append(np.sum(w * f.depth_ppm[s]) / np.sum(w))
        e.append(1 / np.sqrt(np.sum(w)))
        keep.append(i)
c = c.iloc[keep]
d, e = np.array(d), np.array(e)
sig = np.hypot(e, c.err_ppm.to_numpy())
diff = d - c.depth_ppm.to_numpy()
off = np.sum(diff / sig**2) / np.sum(1 / sig**2)
z = (diff - off) / sig
print(
    f"order {o}: Feinstein (averaged) vs CM24 on {len(c)} bins: offset {off:+.0f} ppm, "
    f"median |z| {np.median(np.abs(z)):.3f}, "
    f"fraction |z|>2 {np.mean(np.abs(z) > 2):.3f}, median error ratio F/CM24 {np.median(e / c.err_ppm):.2f}"
)
