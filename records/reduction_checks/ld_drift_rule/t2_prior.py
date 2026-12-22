"""Common prior widths from the grids: rms of the straight-line fit of u(grid) - u(ours) over all detectors."""
import json

import numpy as np
from core import HERE, delta_u, grids

G = grids()
R = {j: [] for j in (0, 1)}
hot, cool = [], []
for (T, d), g in G.items():
    w = g["w"]
    x = 2 * (w - w[0]) / (w[-1] - w[0]) - 1
    A = np.c_[np.ones_like(x), x]
    s = f"{T:19s}{d:9s}{g['star'][0]:5d} K"
    for n in ("stagger", "kurucz_tri", "mps2_tri"):
        if n not in g or (n != "stagger" and "mps1_tri" not in g) or (n == "stagger" and T.startswith("GJ3470b")):
            continue  # Stagger's nearest node is 900 K from GJ 3470
        c = np.linalg.lstsq(A, delta_u(g, n), rcond=None)[0]
        s += f" | {n[:4]} du1 {c[0, 0]:+.4f} {c[1, 0]:+.4f} du2 {c[0, 1]:+.4f} {c[1, 1]:+.4f}"
        for j in (0, 1):
            R[j].append(c[:, j])
        (cool if g["star"][0] < 4700 else hot).append(c.ravel())
    print(s)
P = {f"u{j + 1}": list(np.sqrt((np.array(R[j]) ** 2).mean(0))) for j in (0, 1)}
print("prior widths (alpha, beta):", P, "from", len(R[0]), "detector-grid pairs")
print("cool hosts only (a1 a2 b1 b2):", np.sqrt((np.array(cool) ** 2).mean(0)).round(4), " hot:", np.sqrt((np.array(hot) ** 2).mean(0)).round(4))
json.dump(P, open(f"{HERE}/prior.json", "w"))
