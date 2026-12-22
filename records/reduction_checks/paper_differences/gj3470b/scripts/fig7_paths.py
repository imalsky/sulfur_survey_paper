"""Read Beatty et al. 2024 Fig. 7 (page 16) vector paths from pdftocairo SVG: list stroked paths with their
colour, transform and vertex count, then convert the long data paths to (wavelength, depth) with the tick marks.
usage: fig7_paths.py SVG OUTCSV"""
import re
import sys

import numpy as np

svg = open(sys.argv[1]).read()
paths = re.findall(r'<path([^>]*)/>', svg)
rows = []
for p in paths:
    st = re.search(r'style="([^"]*)"', p)
    d = re.search(r' d="([^"]*)"', p)
    tr = re.search(r'transform="matrix\(([^)]*)\)"', p)
    if not st or "stroke:none" in st.group(1) or not d:
        continue
    col = re.search(r"stroke:(rgb\([^)]*\))", st.group(1))
    sw = re.search(r"stroke-width:([0-9.]+)", st.group(1))
    m = np.array([float(v) for v in tr.group(1).split(",")]) if tr else np.array([1, 0, 0, 1, 0, 0.0])
    nums = re.findall(r"([ML]) ([-0-9.]+) ([-0-9.]+)", d.group(1))
    xy = np.array([[float(a), float(b)] for _, a, b in nums])
    X = m[0] * xy[:, 0] + m[2] * xy[:, 1] + m[4]
    Y = m[1] * xy[:, 0] + m[3] * xy[:, 1] + m[5]
    rows.append((col.group(1) if col else "?", float(sw.group(1)) if sw else 0, X, Y))
# ticks: short strokes of 2 vertices
vt = [(X[0], Y) for c, w, X, Y in rows if len(X) == 2 and abs(X[0] - X[1]) < 1e-3 and abs(Y[0] - Y[1]) < 4]
ht = [(Y[0], X) for c, w, X, Y in rows if len(X) == 2 and abs(Y[0] - Y[1]) < 1e-3 and abs(X[0] - X[1]) < 4]
vx = sorted({round(x, 2) for x, _ in vt})
hy = sorted({round(y, 2) for y, _ in ht})
print("vertical ticks x:", vx)
print("horizontal ticks y:", hy)
long = [(c, w, X, Y) for c, w, X, Y in rows if len(X) > 20]
for c, w, X, Y in long:
    print(f"data path {c} width {w} n {len(X)} x {X.min():.1f}-{X.max():.1f} y {Y.min():.1f}-{Y.max():.1f}")
np.save(sys.argv[2], np.array([(c, w, X, Y) for c, w, X, Y in long], dtype=object), allow_pickle=True)
