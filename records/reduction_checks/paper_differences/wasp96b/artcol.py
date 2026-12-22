"""artcol.py DET NAME: box-column excess (ppm of the 8-px box sum) of the reset-artifact band in seg001 rateints, by
band-centre offset from the trace (as artmap.py groups cells), integrations 1-65, flux-weighted over columns.
Compare with artmap.py's record/ours - 1: if the record is free of the artifact, record/ours - 1 = -excess."""
import glob
import sys

import numpy as np
from astropy.io import fits

DET, NAME = sys.argv[1:3]
mx = 62 if DET == "nrs1" else 58
ypos = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/out/raw/" + DET + "_E.npz")["ypos"]
d = fits.getdata(glob.glob(f"/scratch/imalsky/w96on/s1/{NAME}/*{DET}_rateints.fits")[0], 1).astype(float)
n, ny, nx = d.shape
x0 = 600 if DET == "nrs1" else 50
cols = np.arange(x0, 2040)
rows = np.arange(ny)[:, None]
band = np.zeros(d.shape, bool)
for i in range(min(n, mx - 1)):
    jj = i + 1
    band[i, max(mx - (jj + 2), 0):max(min(mx - jj, ny), 0)] = True
I = np.arange(1, 66)
med = np.nanmedian(np.where(band[I], np.nan, d[I]), 0)
# box with fractional edges approximated by whole rows within ypos +- 4
inbox = np.abs(rows - ypos[None, :]) < 4
boxsum = np.nansum(np.where(inbox, med, 0), 0)
acc = {}
for i in I:
    jj = i + 1
    r0, r1 = mx - (jj + 2), mx - jj
    c = 0.5 * (r0 + r1)
    m = band[i] & inbox
    ex = np.nansum(np.where(m, d[i] - med, 0), 0)
    hit = m.any(0)
    o = np.round(c - ypos).astype(int)
    for oo in np.unique(o[hit][np.isin(np.arange(nx)[hit], cols)]):
        s = hit & (o == oo)
        s[:x0] = False
        s[2040:] = False
        a = acc.setdefault(oo, [0.0, 0.0])
        a[0] += ex[s].sum()
        a[1] += boxsum[s].sum()
print(f"{DET} {NAME}: artifact excess in the box sum (ppm) by band offset: " +
      " ".join(f"{k:+d}:{v[0] / v[1] * 1e6:+6.0f}" for k, v in sorted(acc.items()) if -5 <= k <= 5))
