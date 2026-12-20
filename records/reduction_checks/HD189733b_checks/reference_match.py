"""The F444W pass-bar reference (archive table of Fu et al. 2024) against the authors' Zenodo record 11459715.

usage: reference_match.py REFERENCE_CSV ZENODO_SPECTRUM
The Zenodo file holds centre (um), half width (um), depth and error at full precision; its F444W rows are the 56 of
constant half width 0.0097965 um from 3.896 um. Prints the largest differences in edges, depth and error.
"""

import sys

import numpy as np
import pandas as pd

ref = pd.read_csv(sys.argv[1])
z = np.loadtxt(sys.argv[2])
z = z[np.isclose(z[:, 1], 0.0097965, atol=1e-6) & (z[:, 0] > 3.896)]
z = z[np.argsort(z[:, 0])]
if len(z) != len(ref):
    raise ValueError(f"{len(z)} Zenodo F444W rows against {len(ref)} reference bins")
depth, err = ref["rp/rs"] ** 2, 2 * ref["rp/rs"] * ref["rp/rs_err_low"]
low, high = z[:, 0] - z[:, 1], z[:, 0] + z[:, 1]
print(
    f"{len(ref)} bins; largest |Zenodo - reference|: lower edge {np.abs(low - ref['wave_low']).max():.1e} um, "
    f"upper edge {np.abs(high - ref['wave_hig']).max():.1e} um, depth "
    f"{np.abs(z[:, 2] - depth).max() * 1e6:.3f} ppm, error {np.abs(z[:, 3] - err).max() * 1e6:.3f} ppm"
)
