"""Count the masked points in published BOWIE-ALIGN Eureka! light-curve files.

usage: published_mask_counts.py FILE [FILE ...]
A masked point is stored as 0. A 5 sigma clip of clean data masks almost nothing; a 3 sigma clip masks a few per mille.
"""

import sys

import h5py
import numpy as np

for name in sys.argv[1:]:
    with h5py.File(name) as h:
        for det in ("NRS1", "NRS2"):
            flux = h[f"{det}_light_curves"][:]
            bad = np.logical_not(np.isfinite(flux) & (flux > 0))
            thirds = [f"{b.mean() * 100:.3f}" for b in np.array_split(bad, 3, axis=1)]
            print(
                f"{name.split('/')[-1]} {det}: {flux.shape[0]} bins x {flux.shape[1]} integrations, "
                f"{int(bad.sum())} masked"
                f" ({bad.mean() * 100:.3f} %); by thirds of the visit, %: {', '.join(thirds)}"
            )
