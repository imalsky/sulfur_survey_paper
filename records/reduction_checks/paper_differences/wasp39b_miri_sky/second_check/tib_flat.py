"""Was the Tiberius image left unflattened? Regress its image over the record's calints image on the flat reference."""
import glob
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_check")
from level import P, Z

with fits.open("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits") as h:
    fl = h["SCI"].data.astype(float)
with fits.open(glob.glob(Z + "/ExtendedFigure1*/*calints.fits")[0], memmap=False) as h:
    m = np.nanmedian(np.where(h["DQ"].data & 1, np.nan, h["SCI"].data), axis=0)
for t in ("Tiberius", "SPARTA"):
    s = np.load(glob.glob(Z + f"/ExtendedFigure1*/{t}_science.npy")[0], allow_pickle=False).astype(float)
    b = np.load(glob.glob(Z + f"/ExtendedFigure1*/{t}_bkd.npy")[0], allow_pickle=False).astype(float)
    im = s + (b if t == "SPARTA" else 0)
    r = im[200:380, 11:60] / m[200:380, 11:60]
    f = fl[200:380, 11:60]
    r, f = r / np.nanmedian(r, axis=1, keepdims=True), f / np.nanmedian(f, axis=1, keepdims=True)
    g = np.isfinite(r) & np.isfinite(f) & (abs(r - 1) < 0.1) & (abs(f - 1) < 0.1)
    c = np.polyfit(f[g] - 1, r[g] - 1, 1)
    print(t, "slope of image / calints on the flat:", c[0], "corr", np.corrcoef(f[g], r[g])[0, 1], "residual sd", np.std(r[g] - 1 - np.polyval(c, f[g] - 1)))
    if t == "Tiberius":
        d = np.nanmedian((s - b)[200:380, 32:40], axis=0)
        print("image minus bkd at the trace", d)
print("DONE")
