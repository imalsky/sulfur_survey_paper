"""WASP-39b SOSS: a map of the extra light near columns 1870-1920, the deep frame less a trace interpolated from the columns beside it. The part
inside the bright trace (rows 40-75) holds the residue of its tilt; the light itself shows in the wing, rows 18-38."""
from pathlib import Path
import numpy as np
from astropy.io import fits

T = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf")
S2 = T / "firstpass/pipeline_outputs_directory/Stage2"
im = fits.getdata(S2 / "jw01366001001_04101_00001_nis_deepframe.fits", 1).astype(float)
# trace here is nearly level: model each row as a straight line in column from the clean columns
side = np.r_[1840:1872, 1918:1945]; c = np.arange(1840, 1945)
flux = np.nansum(im[52:75, :], 0)                      # rows of the clean half of the trace
res = np.full((110, c.size), np.nan)
for y in range(110):
    r = im[y, :] / flux
    g = side[np.isfinite(r[side])]
    if g.size < 30: continue
    p = np.polyfit(g - 1890, r[g], 2)
    res[y] = (r[c] - np.polyval(p, c - 1890)) * flux[c]
print("residual (DN/s), rows down, columns", c[20:80:4])
for y in range(4, 80, 2): print(f"{y:3d} " + " ".join(f"{np.nanmean(res[y:y+2, i:i+4]):6.2f}" for i in range(20, 80, 4)))
