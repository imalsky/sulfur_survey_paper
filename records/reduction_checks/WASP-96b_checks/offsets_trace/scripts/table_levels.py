"""Mean level of the Zenodo R100 and pixel exoTEDRF tables against the R300 table, per detector.

Each finer or coarser table is compared with the R300 table over the R300 bins it covers: the pixel table is
averaged (inverse-variance) into each R300 bin; R100 against R300 is compared as error-weighted means over the
common range. A constant shift of one table shows as a difference near 70 ppm on NRS1.

The first argument is the folder where the Zenodo archive is unpacked (unzip of
records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip); it holds WASP-96b_Zenodo/.

usage: table_levels.py ZEN_PARENT
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

Z = Path(sys.argv[1]).resolve() / "WASP-96b_Zenodo" / "Transmission_Spectra"


def read(det, kind):
    """Read the Zenodo transmission table of one kind (R300, R100 or pixel) for one detector."""
    return pd.read_csv(
        f"{Z}/WASP-96b_NIRSpec_G395H_{det.upper()}_transmission_spectrum_PriorLD_Slope_{kind}.csv", comment="#"
    )


for det in ("nrs1", "nrs2"):
    r300, r100, pix = (read(det, k) for k in ("R300", "R100", "pixel"))
    lo, hi = r300.wave - r300.wave_err, r300.wave + r300.wave_err
    d = []
    for a, b, depth in zip(lo, hi, r300.dppm):
        m = (pix.wave >= a) & (pix.wave < b) & np.isfinite(pix.dppm)
        if m.sum() < 3:
            continue
        w = 1 / pix.dppm_err[m] ** 2
        d.append(np.sum(w * pix.dppm[m]) / np.sum(w) - depth)
    d = np.array(d)
    rng = (r100.wave > lo.min()) & (r100.wave < hi.max())
    w1 = 1 / r100.dppm_err[rng] ** 2
    m100 = np.sum(w1 * r100.dppm[rng]) / np.sum(w1)
    w3 = 1 / r300.dppm_err**2
    m300 = np.sum(w3 * r300.dppm) / np.sum(w3)
    print(
        f"{det}: pixel binned to R300 minus R300: n {len(d)}, median {np.median(d):+.1f}, mean {d.mean():+.1f} ppm; "
        f"weighted mean R100 {m100:.1f}, R300 {m300:.1f}, difference {m100 - m300:+.1f} ppm"
    )
