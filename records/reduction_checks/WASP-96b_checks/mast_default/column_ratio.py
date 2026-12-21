"""Per column: paper's exoTEDRF box flux (time median) over MAST default rateints box sums of several widths (no DQ exclusion; flagged NaN -> 0).
Shows the flux level of the paper's curves against a default pipeline, column by column. usage: column_ratio.py DET"""
import glob, sys, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
DET = sys.argv[1]
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
Z = P + "/scratch/par/w96_offsets/zen/WASP-96b_Zenodo/Light_Curves/WASP-96_%s_box_spectra_fullres.fits" % DET
h = fits.open(Z); wave, flux = h[1].data, h[3].data
files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files]).astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
sci = np.where(np.isfinite(sci), sci, 0.0)
med = np.median(sci, axis=0)
x0 = 600 if DET == "nrs1" else 0
tr = np.zeros(2048, int); tr[x0:] = median_filter(np.argmax(med[:, x0:], axis=0), size=21, mode="mirror")
# fractional centroid of the median frame per column (rows +-6 about argmax)
rows = np.arange(sci.shape[1])
def box(a, b):
    out = np.zeros((sci.shape[0], 2048))
    for c in range(x0, 2048):
        r0 = tr[c]
        lo, hi = max(r0 + a, 0), min(r0 + b + 1, sci.shape[1])
        out[:, c] = sci[:, lo:hi, c].sum(axis=1)
    return out
th = np.nanmedian(flux, axis=0)
ok = np.isfinite(th) & (th > 0)
ok[:x0] = False
print(DET, "columns", ok.sum(), "median theirs", np.median(th[ok]))
for name, (a, b) in {"+-4 (9 rows)": (-4, 4), "-4..+3 (8 rows)": (-4, 3), "+-3": (-3, 3), "+-6": (-6, 6)}.items():
    m = np.median(box(a, b), axis=0)
    ok2 = ok & (m > 0)
    r = th[ok2] / m[ok2]
    f = m[ok2]
    q = np.quantile(f, [0, .25, .5, .75, 1])
    byq = [np.median(r[(f >= q[i]) & (f <= q[i + 1])]) for i in range(4)]
    print(f"  box {name:16s}: theirs/MAST median {np.median(r):.4f}  (flux quartiles) {byq[0]:.4f} {byq[1]:.4f} {byq[2]:.4f} {byq[3]:.4f}  total-flux ratio {th[ok2].sum()/m[ok2].sum():.4f}")
