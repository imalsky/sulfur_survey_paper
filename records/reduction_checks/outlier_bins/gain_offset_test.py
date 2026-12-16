"""Find the offset at which the CRDS gain map lines up with a Stage 2 frame.

Gain-map pixels with an extreme value are bad pixels, and the jwst pipeline flags most bad pixels in the science
data quality array. The right offset is the one where the two sets coincide.
Usage: gain_offset_test.py CALINTS_FITS GAIN_FITS
"""

import sys

import numpy as np
from astropy.io import fits

GAIN_OFF = 0.2  # a gain-map pixel this far from the map's median, as a fraction, is called bad
DO_NOT_USE = 1

with fits.open(sys.argv[1]) as hdul:
    hdr = hdul[0].header
    dq = hdul["DQ"].data[0]
x0, y0, nx, ny = hdr["SUBSTRT1"], hdr["SUBSTRT2"], hdr["SUBSIZE1"], hdr["SUBSIZE2"]
gain_hdr = fits.getheader(sys.argv[2])
gain_map = fits.getdata(sys.argv[2])
gx, gy = gain_hdr["SUBSTRT1"], gain_hdr["SUBSTRT2"]
print(f"science SUBSTRT1,2 = {x0},{y0}  size {nx}x{ny};  gain SUBSTRT1,2 = {gx},{gy}  shape {gain_map.shape}")
flagged = (dq & DO_NOT_USE) > 0
print(f"science pixels flagged DO_NOT_USE: {flagged.sum()}")
for dy in (-1, 0, 1, 2):
    for dx in (-1, 0, 1, 2):
        ys, xs = y0 - gy + dy, x0 - gx + dx
        if ys < 0 or xs < 0:
            continue
        g = gain_map[ys : ys + ny, xs : xs + nx]
        if g.shape[0] != ny:
            continue
        seen = flagged[:, : g.shape[1]]  # an offset in x leaves the map one column short, as in Eureka!
        bad = np.abs(g / np.median(gain_map) - 1.0) > GAIN_OFF
        note = "  <- Eureka! 1.4" if (dy, dx) == (1, 1) else ""
        print(
            f"offset dy={dy:+d} dx={dx:+d}: bad-gain pixels {bad.sum():4d}, "
            f"on a flagged pixel {(bad & seen).sum():4d}{note}"
        )
