"""The test idea on small synthetic uncal-like files (no CHECKSUM, last HDU ASDF): the shipped checksums_verify and the
proposed fits_complete on a complete file, one block short, cut at the ASDF HDU boundary, and one zero block extra.

usage: synthetic_cases.py OLD_PIPELINE_DIR OUT_DIR   (OLD_PIPELINE_DIR as for check_fix.py)
"""

import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
out = sys.argv[2]
sys.argv = sys.argv[:2]
from check_fix import fits_complete, query_mast  # noqa: E402

import os  # noqa: E402

os.makedirs(out, exist_ok=True)
asdf = fits.BinTableHDU.from_columns(
    [fits.Column(name="ASDF_METADATA", format="8641B", array=np.zeros((1, 8641), "u1"))], name="ASDF"
)
hdul = fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.arange(40960, dtype=np.uint16), name="SCI"), asdf])
good = f"{out}/good_uncal.fits"
hdul.writeto(good, overwrite=True)
raw = open(good, "rb").read()
asdf_start = fits.open(good)["ASDF"].fileinfo()["hdrLoc"]
cases = {
    "complete": raw,
    "one_block_short": raw[:-2880],
    "cut_before_asdf": raw[:asdf_start],
    "one_zero_block_extra": raw + bytes(2880),
}
for name, b in cases.items():
    p = f"{out}/{name}_uncal.fits"
    open(p, "wb").write(b)
    try:
        fc = fits_complete(p)
    except Exception as e:
        fc = f"raised {type(e).__name__}"
    print(name, len(b), "checksums_verify", query_mast.checksums_verify(p), "fits_complete", fc)
