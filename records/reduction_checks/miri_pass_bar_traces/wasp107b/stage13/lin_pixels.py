"""Where the custom linearity file (Welbanks et al. 2024 record, the file of Dyrek et al. 2024) differs from the pmap 1535
default (jwst_miri_linearity_0032) on this visit's ramps.

For one integration (segment 5, integration 100) and the trace columns 33-39, each pixel's raw ramp is corrected with
both files' polynomials (sum c_k DN^k), the slope fitted over groups 1-38 (as our recipe keeps), and two numbers are
printed per detector row: the slope ratio custom/default at column 36, and the sensitivity of that ratio to the flux,
d ln(ratio) / d ln(flux) (x 1e4; 100 means a 1 % change of the transit depth), from the ramp scaled by 0.98.
This is a model of the step, not jwst's linearity step itself.

usage: python lin_pixels.py   (prints)
"""

import glob

import h5py
import numpy as np
from astropy.io import fits

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
UNCAL = f"{PAPER}/data/inhouse_reductions/WASP-107b_MIRI_LRS/uncal/jw01280001001_04103_00001-seg005_mirimage_uncal.fits"
DEFAULT = "/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_linearity_0032.fits"
CUSTOM = (
    f"{PAPER}/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/"
    "MIRI_LRS_ECFs/jwst_miri_linearity_slitless_pmap1084_WASP107b.fits"
)
with fits.open(UNCAL) as h:
    y0, x0 = h[0].header["SUBSTRT2"] - 1, h[0].header["SUBSTRT1"] - 1
    ny, nx = h[0].header["SUBSIZE2"], h[0].header["SUBSIZE1"]
    ramp = h["SCI"].section[100, :, :, :].astype(float)
a = fits.getdata(DEFAULT, "COEFFS")[:, y0 : y0 + ny, x0 : x0 + nx]
b = fits.getdata(CUSTOM, "COEFFS")[:, y0 : y0 + ny, x0 : x0 + nx]
diff = (a != b).any(axis=0)
r, c = np.nonzero(diff)
print(
    f"pixels that differ: {diff.sum()} of {diff.size}, subarray rows {r.min()}-{r.max()}, columns {c.min()}-{c.max()}"
)
spec = glob.glob(f"{PAPER}/data/inhouse_reductions/WASP-107b_MIRI_LRS/mirimage/Stage3/S3_*/ap5_bg11/S3_*SpecData.h5")[0]
with h5py.File(spec) as f:
    xrow, wave = f["x"][:], f["wave_1d"][:]


def slope(coef, row, col, scale):
    dn = ramp[0, row, col] + (ramp[:, row, col] - ramp[0, row, col]) * scale
    lin = sum(coef[k, row, col] * dn**k for k in range(5))
    return np.polyfit(np.arange(1, 39), lin[1:39], 1)[0]


print("row  wave_um  DN(g38-g0) col36  ratio col36  dln(ratio)/dln(flux) x1e4, columns 33-39")
for row in (385, 370, 355, 340, 325, 310, 305, 295, 280, 265, 250):
    sens, ratio36 = [], None
    for col in range(33, 40):
        q = [slope(b, row, col, s) / slope(a, row, col, s) for s in (1.0, 0.98)]
        sens.append((np.log(q[0]) - np.log(q[1])) / np.log(1 / 0.98) * 1e4)
        if col == 36:
            ratio36 = q[0]
    wl = wave[np.argmin(np.abs(xrow - row))]
    print(
        f"{row} {wl:7.3f} {ramp[38, row, 36] - ramp[0, row, 36]:9.0f} {ratio36:10.5f}  "
        + " ".join(f"{s:6.1f}" for s in sens)
    )
