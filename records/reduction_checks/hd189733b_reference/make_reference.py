"""Write the HD 189733b NIRCam pass-bar references from the uncorrected spectrum of Zhang et al. 2025 (AJ 169, 38).

usage: make_reference.py ARCHIVE_TABLE OUT_DIR

The NASA Exoplanet Archive table of Zhang et al. 2025 lists both GO 1633 transits on 0.05 um bins: F322W2 from
2.425 um, then F444W from 3.925 um. The bin at 3.925 um appears once for each filter, so the table is split at the
second occurrence. Depth (percent, with upper and lower errors) becomes the survey's rp/rs format.
"""

import pathlib
import sys

import numpy as np
import pandas as pd
from astropy.io import ascii as asc

PERCENT = 1e-2

table, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
t = asc.read(table, format="ipac")
wave = np.asarray(t["CENTRALWAVELNG"], dtype=np.float64)
width = np.asarray(t["BANDWIDTH"], dtype=np.float64)
depth = np.asarray(t["PL_TRANDEP"], dtype=np.float64) * PERCENT
rp = np.sqrt(depth)
frame = pd.DataFrame(
    {
        "wave": wave,
        "wave_low": wave - width / 2,
        "wave_hig": wave + width / 2,
        "rp/rs": rp,
        "rp/rs_err_low": -np.asarray(t["PL_TRANDEPERR2"], dtype=np.float64) * PERCENT / (2 * rp),
        "rp/rs_err_hih": np.asarray(t["PL_TRANDEPERR1"], dtype=np.float64) * PERCENT / (2 * rp),
    }
)
restart = int(np.flatnonzero(np.diff(wave) <= 0)[0]) + 1  # the F444W list starts where the wavelength steps back
for name, part in (("F322W2", frame.iloc[:restart]), ("F444W", frame.iloc[restart:])):
    part.reset_index(drop=True).to_csv(out / f"{name}_Zhang.csv")
    print(f"{name}: {len(part)} bins, {part.wave_low.min():.3f}-{part.wave_hig.max():.3f} um")
