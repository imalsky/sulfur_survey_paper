"""How Eureka! 1.4's per-file smoothing of the bias scale factor behaves at file edges, on a real G395H visit.

usage: smooth_edges.py SEG1_TABLE SEG2_TABLE SEG3_TABLE
The tables are a visit's raw group-1 bias scale factors per integration, one per raw file (HAT-P-30b, written by
Eureka! Stage 1). Compared: Eureka!'s smooth() applied per file, as Stage 1 does, against smooth() on the joined
visit; and smooth() on a straight line (to see a shift or edge bias with no noise).
"""

import sys

import numpy as np
from astropy.table import Table
from eureka.lib.smooth import smooth

W = 30
segs = [np.asarray(Table.read(f, format="ascii.ecsv")["group1"], float) for f in sys.argv[1:]]
joined = np.concatenate(segs)
per_file = np.concatenate([smooth(s, W) for s in segs])
whole = smooth(joined, W)
d = per_file - whole
edges = np.cumsum([s.size for s in segs])[:-1]
print(
    f"files {[s.size for s in segs]}; raw scale factor: median {np.median(joined):.6f}, point-to-point scatter"
    f" {np.std(np.diff(joined)) / np.sqrt(2):.2e}"
)
for e in edges:
    w = slice(e - W, e + W)
    k = np.argmax(np.abs(d[w])) + e - W
    print(
        f"  boundary {e}: per-file minus whole-visit smoothing, largest {d[k]:+.2e} at integration {k};"
        f" nonzero (>1e-9) from {e - W + np.argmax(np.abs(d[w]) > 1e-9)} to"
        f" {e - W + len(d[w]) - 1 - np.argmax(np.abs(d[w])[::-1] > 1e-9)}"
    )
far = np.ones(d.size, bool)
for e in np.r_[0, edges, d.size]:
    far[max(0, e - W) : e + W] = False
print(f"  away from every edge: largest |difference| {np.max(np.abs(d[far])):.1e}")
x = np.arange(200, dtype=float)
line = smooth(1 + 1e-5 * x, W) - (1 + 1e-5 * x)
print(
    f"straight line of slope 1e-5 per integration: smooth() minus line in the middle {np.median(line[50:150]):+.2e}"
    f" (a shift of {np.median(line[50:150]) / 1e-5:+.2f} integrations); at the first and last point {line[0]:+.2e},"
    f" {line[-1]:+.2e}"
)
