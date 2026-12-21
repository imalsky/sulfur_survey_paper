"""Off-trace level in the archive rateints relative to the 8-row box flux: 8 x (column median of rows |y-trace|>=9,
and >=8 as exoTEDRF's 16-px mask leaves) / box(-4..+3), per column, OOT and in-transit; and its transit-change.
Tells what an exoTEDRF-style column-median subtraction removes from the box, and bounds a dilution hidden by it."""
import glob, sys
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
for DET in ("nrs1", "nrs2"):
    files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files]).astype(float)
    dq = np.concatenate([fits.getdata(f, "DQ") for f in files])
    bad = ((dq & 1) > 0).any(0)
    sci[:, bad] = np.nan
    med = np.nanmedian(sci, 0)
    tr = median_filter(np.nanargmax(np.where(np.isfinite(med), med, -1), axis=0), size=21, mode="mirror")
    rel = np.arange(sci.shape[1])[:, None] - tr[None, :]
    box = (rel >= -4) & (rel <= 3)
    lit = np.nanmax(med, 0) > 0.2 * np.nanpercentile(np.nanmax(med, 0), 95)
    for lim in (8, 9, 12):
        off = np.abs(rel) >= lim
        bk = np.nanmedian(np.where(off[None], sci, np.nan), axis=1)  # n x nx
        bx = np.nansum(np.where(box[None], sci, 0), axis=1)
        frac = 8 * bk / bx
        f_oot = np.nanmedian(frac[:60][:, lit], 0)
        print(f"{DET} rows |rel|>={lim}: 8*bkg/box median over lit columns {np.nanmedian(f_oot)*100:.3f} % (16-84%: {np.nanpercentile(f_oot,16)*100:.3f} {np.nanpercentile(f_oot,84)*100:.3f});"
              f" bkg DN/s median {np.nanmedian(bk[:60][:, lit]):.3f}; in-transit(80-120)/OOT(0-60) bkg ratio {np.nanmedian(bk[80:120][:, lit])/np.nanmedian(bk[:60][:, lit]):.4f}"
              f" box ratio {np.nanmedian(bx[80:120][:, lit])/np.nanmedian(bx[:60][:, lit]):.4f}")
    dark = ~lit
    if dark.sum() > 50:
        print(f"{DET} unlit columns ({dark.sum()}) median level DN/s {np.nanmedian(sci[:, :, dark]):.3f}")
