"""What is held fixed by the injection (rows >= 10 from the trace): stellar wings or sky? Median ramp increment
(last - first group, first 100 integrations of seg001, raw DN) per row offset from the trace and column band."""
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
h = fits.open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/uncal/jw05924008001_04101_00001-seg001_nrs2_uncal.fits")
sci = h["SCI"].data[:100].astype(np.float64)
incr = np.median(sci[:, -1] - sci[:, 0], axis=0)  # (32, 2048)
trace = np.rint(median_filter(np.argmax(incr, axis=0).astype(float), size=51, mode="nearest")).astype(int)
rows = np.arange(32)[:, None]
off = rows - trace[None]
star = np.array([incr[max(t - 4, 0):t + 5, c].sum() for c, t in enumerate(trace)])
print("offset:  " + " ".join(f"{o:>7d}" for o in range(-14, 15, 2)))
for lo, hi in ((200, 500), (500, 900), (900, 1300), (1300, 1700), (1700, 2000)):
    vals = []
    for o in range(-14, 15, 2):
        m = (off == o)
        m[:, :lo] = False
        m[:, hi:] = False
        vals.append(np.median(incr[m]) if m.sum() > 20 else np.nan)
    print(f"{lo:4d}-{hi:4d} star {np.median(star[lo:hi]):9.0f}: " + " ".join(f"{v:7.1f}" for v in vals))
