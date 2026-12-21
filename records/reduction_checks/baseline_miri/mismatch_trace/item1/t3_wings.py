"""T3: level of the median background-subtracted frame in the profile wings (columns 6-10 from the trace centre, inside the 11-column background gap)
as a fraction of the background per pixel, per detector row, for the five visits.  A background that is not flat across the 11-column gap shows as
a wing level that jumps with row; the star's own PSF wings change smoothly with wavelength."""
import sys; sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1")
import h5py, numpy as np
from lcfit5 import *
for key in VISITS:
    with h5py.File(s3file(key), "r") as f:
        med = f["medflux"][:].astype(float); x = f["x"][:]; w = f["wave_1d"][:].astype(float); sk = f["skylev"][:].astype(float)
    skm = np.nanmedian(sk, 0)
    ctr = 25
    left = med[ctr-10:ctr-5, :].mean(0); right = med[ctr+6:ctr+11, :].mean(0)
    core = med[ctr-5:ctr+6, :].sum(0)
    lf, rf = left/skm, right/skm
    order = np.argsort(w)
    print(f"\n{key}: wing level / background per pixel (%), blocks of 10 detector rows; rows sorted by wavelength")
    print(" um     left-wing  right-wing   core/(11*bkg)")
    for lo in np.arange(8.0, 12.01, 0.25):
        s = (w >= lo) & (w < lo+0.25)
        if s.sum() == 0: continue
        print(f"{lo:5.2f}  {100*np.nanmean(lf[s]):8.3f}  {100*np.nanmean(rf[s]):8.3f}   {np.nanmean(core[s]/(11*skm[s])):8.3f}")
