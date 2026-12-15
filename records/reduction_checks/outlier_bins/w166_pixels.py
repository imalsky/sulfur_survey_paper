"""Gain under both cuts and the old median frame around WASP-166b's suspect columns. usage: w166_pixels.py SPECDATA GAIN"""
import sys

import h5py
import numpy as np
from astropy.io import fits

Y0 = 946 - 897   # SUB2048 science start row minus the gain map's, 0-based (HAT-P-12b header; same subarray assumed)
X0 = 766         # the Stage 3 window start
with h5py.File(sys.argv[1]) as f:
    med = f["medflux"][:]
    print("medflux", med.shape, "attrs:", {k: (v if np.size(v) < 4 else "...") for k, v in list(f.attrs.items())[:6]})
gain = fits.getdata(sys.argv[2])
cols = np.arange(325, 334)
np.set_printoptions(linewidth=200, precision=2, suppress=True)
print("array columns", cols, "= detector x", cols + X0)
for name, dy, dx in (("gain, right cut", 0, 0), ("gain, Eureka! 1.4 cut", 1, 1)):
    print(name)
    for y in range(11, 20):
        print(f"  row {y}: ", gain[Y0 + dy + y, cols + X0 + dx])
print("old median frame (e-)")
for y in range(11, 20):
    print(f"  row {y}: ", np.round(med[y, cols]).astype(int))
