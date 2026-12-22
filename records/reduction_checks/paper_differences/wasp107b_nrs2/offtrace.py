"""Off-trace level in Stage 2 calints (no background subtracted), per column: median over integrations of the
median of rows |y - trace| >= 9, and the trace-box (9 rows) flux, so the additive a reduction without background
subtraction carries in its aperture can be put next to the stellar flux.  usage: offtrace.py CALINTS_DIR OUT_CSV"""
import glob, sys
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.ndimage import median_filter
files = sorted(glob.glob(sys.argv[1] + "/*calints.fits"))
lev, box, nint = [], [], 0
for f in files:
    with fits.open(f) as h:
        sci = h["SCI"].data[::10].astype(float)  # every 10th integration
        dq = h["DQ"].data[::10]
    sci[dq % 2 == 1] = np.nan
    img = np.nanmedian(sci, axis=0)
    ycol = np.argmax(median_filter(np.nan_to_num(img), size=(1, 31)), axis=0)
    xx = np.arange(img.shape[1]); ok = (xx > 20) & (xx < img.shape[1] - 20)
    yc = np.rint(np.polyval(np.polyfit(xx[ok], ycol[ok], 3), xx)).astype(int)
    rows = np.arange(img.shape[0])[:, None]
    far = np.abs(rows - yc[None, :]) >= 9
    ap = np.abs(rows - yc[None, :]) <= 4
    lev.append(np.nanmedian(np.where(far[None], sci, np.nan), axis=(0, 1)))
    box.append(np.nanmedian(np.nansum(np.where(ap[None], sci, 0), axis=1), axis=0))
lev, box = np.nanmean(lev, axis=0), np.nanmean(box, axis=0)
pd.DataFrame({"col": np.arange(len(lev)), "offtrace_per_pixel": lev, "box9_flux": box}).to_csv(sys.argv[2], index=False)
print(f"off-trace level per pixel: median {np.nanmedian(lev):+.4g}, blue third {np.nanmedian(lev[:680]):+.4g}, red third {np.nanmedian(lev[-680:]):+.4g}; "
      f"9-row level / box flux: blue {np.nanmedian(9*lev[:680]/box[:680]):+.3e}, red {np.nanmedian(9*lev[-680:]/box[-680:]):+.3e}")
