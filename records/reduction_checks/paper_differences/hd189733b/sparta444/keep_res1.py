"""Pass 1 helper: copy the RESIDUALS1 HDU of one SPARTA rateints file to res1_<name>, so the big file can go.
usage: keep_res1.py RATEINTS"""
import os
import sys

from astropy.io import fits

src = sys.argv[1]
with fits.open(src) as h:
    out = fits.HDUList([fits.PrimaryHDU(header=h[0].header), fits.ImageHDU(h["RESIDUALS1"].data, name="RESIDUALS1")])
    tmp = "res1_" + os.path.basename(src) + ".tmp"
    out.writeto(tmp, overwrite=True)
os.replace(tmp, "res1_" + os.path.basename(src))
