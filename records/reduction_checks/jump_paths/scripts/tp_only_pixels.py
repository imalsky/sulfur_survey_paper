"""Where are the JUMP flags that the two-point path sets and the sigma-clip path does not?

usage: tp_only_pixels.py WORK_DIR INPUT
Counts flagged differences (group 2 or 3) by tp only, split into: pixels with a bad-pixel PIXELDQ bit (any bit
other than 0), their four neighbours, pixels flagged in at least half of the integrations, and the rest.
"""

import glob
import sys

import numpy as np
from astropy.io import fits

work, inp = sys.argv[1], sys.argv[2]
JUMP = 4


def gdq(m):
    """Return GROUPDQ and PIXELDQ of one jump path."""
    j = glob.glob(f"{work}/runs/{inp}_{m}/s1/S1_*/*_jump.fits")[0]
    return fits.getdata(j, "GROUPDQ"), fits.getdata(j, "PIXELDQ")


ga, pdq = gdq("sc")
gb, _ = gdq("tp")
ja = (ga[:, 1:] & JUMP) > 0
jb = (gb[:, 1:] & JUMP) > 0
ob = jb & np.logical_not(ja)
cols = slice(766, 2040)
bad = pdq != 0
bad[:, :4] = bad[:, -4:] = False  # reference columns
nb = np.zeros_like(bad)
nb[1:] |= bad[:-1]
nb[:-1] |= bad[1:]
nb[:, 1:] |= bad[:, :-1]
nb[:, :-1] |= bad[:, 1:]
nb &= np.logical_not(bad)
often = jb.any(axis=1).mean(axis=0) >= 0.5
cnt = ob.sum(axis=(0, 1))
tot = cnt[:, cols].sum()
print(
    f"{inp}: differences flagged by tp only (science columns 766-2039): {tot};"
    f" by sc only {(ja & np.logical_not(jb))[:, :, :, cols].sum()}"
)
print(
    f"  on bad pixels (PIXELDQ != 0): {cnt[:, cols][bad[:, cols]].sum()}"
    f"  ({bad[:, cols].sum()} such pixels in the window)"
)
print(f"  on their four neighbours: {cnt[:, cols][nb[:, cols]].sum()}")
print(
    f"  on pixels tp flags in >= half the integrations: {cnt[:, cols][often[:, cols]].sum()}"
    f" ({often[:, cols].sum()} pixels)"
)
rest = np.logical_not(bad | nb | often)
print(
    f"  elsewhere: {cnt[:, cols][rest[:, cols]].sum()}"
    f" (rate {cnt[:, cols][rest[:, cols]].sum() / (ob.shape[0] * 2 * rest[:, cols].sum()):.2e} per difference)"
)
ra = ja[:, :, :, cols][:, :, rest[:, cols]].sum()
rb = jb[:, :, :, cols][:, :, rest[:, cols]].sum()
print(f"  flags on ordinary pixels (not bad, not neighbour, not often): sc {ra}, tp {rb}")
