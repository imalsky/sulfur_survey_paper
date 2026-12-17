"""Fraction of JUMP_DET flags along the trace column of a MIRI LRS calints file, by wavelength range."""

import sys

import numpy as np
from astropy.io import fits

JUMP_DET = 4
TRACE_COLUMN = 36

with fits.open(sys.argv[1]) as hdul:
    dq = hdul["DQ"].data[:, :, TRACE_COLUMN]
    wave = hdul["WAVELENGTH"].data[:, TRACE_COLUMN]
    print("NGROUPS", hdul[0].header["NGROUPS"], "NINTS in file", dq.shape[0])
flag = (dq & JUMP_DET) > 0
for low, high in ((5.0, 7.0), (7.0, 10.0), (10.0, 12.0)):
    rows = (wave >= low) & (wave < high)
    print(
        f"{low:4.1f}-{high:4.1f} um: {int(rows.sum()):3d} rows, flagged {100 * flag[:, rows].mean():5.1f} %,"
        f" rows flagged in every integration {int(flag[:, rows].all(axis=0).sum())}"
    )
