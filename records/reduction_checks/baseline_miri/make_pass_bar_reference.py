"""Write the pass-bar reference table of WASP-39b MIRI LRS from the published Eureka! spectrum of Powell et al. 2024.

usage: make_pass_bar_reference.py SPECTRUM_H5 OUT_CSV

SPECTRUM_H5 is Figure2_Spectra/spectra/Eureka!-wasp-39b-spectrum.h5 of Zenodo 10055845: bin centre and half width
(um), transit depth and its error (ppm). OUT_CSV holds every bin in the columns compare.py reads (Rp/R* and its
errors). The script refuses bins that do not touch, since the width column would then not be the half width.
"""

import pathlib
import sys

import h5py
import numpy as np
import pandas as pd

PPM = 1e-6
EDGE_TOLERANCE_UM = 1e-9  # the published centres and half widths are exact multiples of 0.125 um

source, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
with h5py.File(source, "r") as f:
    centre, half = f["wavelength"][()], f["wavelength_error"][()]
    depth, err = f["dppm"][()] * PPM, f["dppm_error"][()] * PPM
low, high = centre - half, centre + half
if np.abs(low[1:] - high[:-1]).max() > EDGE_TOLERANCE_UM:
    sys.exit(f"bins of {source} do not touch: wavelength_error is not the half width")
radius = np.sqrt(depth)
table = pd.DataFrame(
    {
        "wave": centre,
        "wave_low": low,
        "wave_hig": high,
        "rp/rs": radius,
        "rp/rs_err_low": err / (2 * radius),
        "rp/rs_err_hih": err / (2 * radius),
    }
)
table.to_csv(out, float_format="%.10g")
print(
    f"{source.name}: {len(table)} bins, {low.min():.3f}-{high.max():.3f} um, median depth error "
    f"{np.median(err) / PPM:.0f} ppm -> {out.name}"
)
