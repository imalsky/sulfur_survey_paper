"""HAT-P-1b NRS2: apply the pipeline flat field to the noflat Stage 2 product where it is defined, in DN/s.

jwst 2.0.1 with CRDS jwst_1535 leaves the flat-fielded product NaN off the trace (aperture NaN fraction equal to
noflat), which breaks the Stage 3 background. Here r = noflat / flatcal (= flat / photom) is normalised per column by
its median over the trace rows (+-3), giving the relative pixel flat within each column; the hybrid is noflat / that,
and noflat where the flat is undefined. SCI and ERR are divided alike; everything else is copied.
usage: hybridflat.py NOFLAT_DIR FLAT_DIR OUT_DIR"""
import glob
import os
import sys

import numpy as np
from astropy.io import fits

nd, fd, od = sys.argv[1:4]
os.makedirs(od, exist_ok=True)
for nf in sorted(glob.glob(f"{nd}/*_calints.fits")):
    ff = f"{fd}/{os.path.basename(nf)}"
    N, F = fits.open(nf), fits.open(ff)
    sN = N["SCI"].data.astype(float)
    sF = F["SCI"].data.astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.nanmedian(sN / sF, axis=0)  # static per pixel (flat / photom)
    med = np.nanmedian(sN, axis=0)
    rows = np.nanargmax(np.nan_to_num(med, nan=-1e30), axis=0)
    rel = np.full_like(r, np.nan)
    for c in range(r.shape[1]):
        rs = slice(max(rows[c] - 3, 0), rows[c] + 4)
        m = np.nanmedian(r[rs, c])
        if np.isfinite(m) and m != 0:
            rel[:, c] = r[:, c] / m
    use = np.isfinite(rel) & (rel > 0.5) & (rel < 2.0)
    div = np.where(use, rel, 1.0).astype(np.float32)
    N["SCI"].data = (N["SCI"].data / div[None]).astype(N["SCI"].data.dtype)
    N["ERR"].data = (N["ERR"].data / div[None]).astype(N["ERR"].data.dtype)
    out = f"{od}/{os.path.basename(nf)}"
    N.writeto(out + ".tmp.fits", overwrite=True)
    os.replace(out + ".tmp.fits", out)
    ap = np.zeros_like(use)
    for c in range(r.shape[1]):
        ap[max(rows[c] - 3, 0): rows[c] + 4, c] = True
    print(os.path.basename(nf), f"flat applied to {use.mean():.3f} of pixels, {use[ap].mean():.3f} of aperture pixels; "
          f"aperture rel-flat rms {np.nanstd(rel[ap & use]):.4f}")
