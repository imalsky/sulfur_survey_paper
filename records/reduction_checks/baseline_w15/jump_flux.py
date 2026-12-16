"""Where the published Stage 1 images of WASP-15b exceed ours after the transit.

The question is whether the excess is in the pixels our jump step flags, or everywhere.

usage: jump_flux.py PUBLISHED_STAGE1_DIR OUR_STAGE1_DIR
Integrations 535-684 (the baseline after the transit) are read from the last file of each set. The published
files cut the visit at 260 and 520, the archive files at 230 and 460. The aperture is 4 rows each side of the
brightest row of each column, on our median image.
"""

import pathlib
import sys

import numpy as np
from astropy.io import fits

JUMP_DET, HALF_WIDTH, PPM = 4, 4, 1e6
START = {"published": 520, "ours": 460}
FIRST, LAST = 535, 685


def last_file(folder: str, key: str) -> tuple[np.ndarray, np.ndarray]:
    """Return the images and data-quality flags of integrations FIRST to LAST from the last file of a Stage 1 set."""
    path = sorted(pathlib.Path(folder).glob("*seg003*rateints.fits"))[-1]
    with fits.open(path) as hdul:
        rows = slice(FIRST - START[key], LAST - START[key])
        return hdul["SCI"].data[rows].astype(float), hdul["DQ"].data[rows]


published, _ = last_file(sys.argv[1], "published")
ours, dq = last_file(sys.argv[2], "ours")
median = np.nanmedian(ours, axis=0)
peak = np.nanargmax(np.nan_to_num(median), axis=0)
row = np.arange(median.shape[0])[:, None]
aperture = np.abs(row - peak[None, :]) <= HALF_WIDTH
bright = np.nanmax(np.nan_to_num(median), axis=0) > 0.2 * np.nanpercentile(np.nanmax(np.nan_to_num(median), axis=0), 90)
use = aperture & bright[None, :] & np.isfinite(median)
good = np.isfinite(published) & np.isfinite(ours) & use[None]
flagged = good & ((dq & JUMP_DET) > 0)
clean = good & np.logical_not(flagged)
total = ours[good].sum()
diff = published - ours
print(
    f"integrations {FIRST}-{LAST - 1}, aperture pixels {int(use.sum())}, "
    f"flagged share of pixel-integrations {flagged.sum() / good.sum():.5f}"
)
print(f"published minus ours, all pixels: {diff[good].sum() / total * PPM:8.1f} ppm of the aperture flux")
print(f"  from pixels our jump step flagged:  {diff[flagged].sum() / total * PPM:8.1f} ppm")
print(f"  from pixels it did not flag:        {diff[clean].sum() / total * PPM:8.1f} ppm")
print(
    f"mean of (published - ours) / ours per pixel: flagged {np.mean(diff[flagged] / ours[flagged]) * PPM:9.1f} ppm, "
    f"not flagged {np.mean(diff[clean] / ours[clean]) * PPM:9.1f} ppm"
)
