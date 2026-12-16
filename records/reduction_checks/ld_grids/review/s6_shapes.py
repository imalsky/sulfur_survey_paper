"""Item 6 detail: where the largest per-bin changes (MPS1 nearest minus Stagger) sit.

Also the knife-edge of the nearest node.
"""

import numpy as np
import pandas as pd
import rv

bb = pd.read_csv(rv.PAPER / "scratch/ld_grids/bias_bins.csv")
for planet, mode in (("HAT-P-12b", "G395M"), ("Kepler-12b", "PRISM"), ("WASP-80b", "F322W2"), ("WASP-80b", "F444W")):
    q = bb[(bb.planet == planet) & (bb["mode"] == mode) & (bb.test == "mps1") & (bb.truth == "stagger")].sort_values(
        "wave_um"
    )
    y, x = q.bias_ppm.to_numpy(), q.wave_um.to_numpy()
    k = np.argsort(-np.abs(y - y.mean()))[:6]
    print(
        f"{planet} {mode}: n {len(y)} mean {y.mean():+.1f}; largest departures from the mean at (um: ppm)",
        [(round(float(x[i]), 3), round(float(y[i] - y.mean()), 1)) for i in sorted(k)],
    )
    print("   every 4th bin:", [(round(float(a), 2), round(float(b_), 0)) for a, b_ in zip(x[::4], y[::4])])

# knife-edge: distance of each star from the nearest-node flip point of MPS1, per axis
cov = pd.read_csv(rv.PAPER / "scratch/ld_grids/coverage.csv")
c = cov[cov.grid == "mps1"]
print("\nMPS1 nearest node: offsets (node - star), from coverage.csv")
print(
    c[
        [
            "planet",
            "teff",
            "logg",
            "mh",
            "node_teff",
            "node_logg",
            "node_mh",
            "d_teff",
            "d_logg",
            "d_mh",
            "trilinear_cuboid",
        ]
    ].to_string(index=False)
)
