"""artamp.py DET NAME...: reset-artifact amplitude in the seg001 rateints of each s1_seg.py run: for pixels in the
band (utils.mask_reset_artifact rows) at integrations 1-65, rate / (median rate of that pixel over integrations
1-65 where it is outside the band) - 1, flux-weighted, by row offset from the trace centre (round-2 ypos) and
in the box. Also the box-summed column excess (ppm of the box sum)."""
import glob
import sys

import numpy as np
from astropy.io import fits

DET = sys.argv[1]
mx = 62 if DET == "nrs1" else 58
ypos = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/out/raw/" + DET + "_E.npz")["ypos"]
x0 = 600 if DET == "nrs1" else 50
cols = np.arange(x0, 2040)
for name in sys.argv[2:]:
    d = fits.getdata(glob.glob(f"/scratch/imalsky/w96on/s1/{name}/*{DET}_rateints.fits")[0], 1).astype(float)
    n, ny, nx = d.shape
    band = np.zeros(d.shape, bool)
    for i in range(min(n, mx - 1)):
        jj = i + 1
        band[i, max(mx - (jj + 2), 0):max(min(mx - jj, ny), 0)] = True
    I = np.arange(1, 66)
    ref = np.where(band[I], np.nan, d[I])
    med = np.nanmedian(ref, 0)
    rows = np.arange(ny)[:, None]
    yp = ypos[None, :]
    off = np.round(rows - yp).astype(int)
    out = []
    for o in range(-5, 6):
        num = den = 0.0
        for i in I:
            m = band[i] & (off == o)
            m[:, :x0] = False
            m[:, 2040:] = False
            num += np.nansum((d[i][m] - med[m]))
            den += np.nansum(med[m])
        out.append(f"{o:+d}:{num / den * 1e6:+7.0f}" if den > 0 else f"{o:+d}: --")
    # box-summed excess
    inbox = np.abs(rows - yp) <= 4
    col_ex = []
    for i in I:
        m = band[i] & inbox
        if m[:, cols].any():
            col_ex.append(np.nansum((d[i] - med)[m][None]) / np.nansum(np.where(inbox, med, 0)[:, cols]) * 1e6)
    print(f"{DET} {name:6s} band-pixel excess by offset (ppm of pixel): " + " ".join(out))
