"""Raw NRS2 ramps (uncal seg002, integrations 447-892): per integration, pixels with a group-to-group jump above
THR DN (difference minus the pixel's median difference in that integration), split into aperture rows (trace +-4)
and the rest; the summed jump DN in each. Looks for a cosmic-ray shower or snowball near the trace during the
integrations of the published curve's ingress bump (536-600). Writes r9/raw_jumps.csv."""
import numpy as np
from astropy.io import fits
F = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/uncal/jw05924008001_04101_00001-seg002_nrs2_uncal.fits"
THR = 200.0
with fits.open(F, memmap=False) as h:
    d = h["SCI"].data  # (nint, ngroup, 32, 2048) uint16
    i0 = h[0].header["INTSTART"]
    out = []
    for k in range(d.shape[0]):
        r = d[k].astype(np.float32)
        df = np.diff(r, axis=0)
        ex = df - np.median(df, axis=0)
        hit = ex.max(axis=0) > THR
        ap = np.zeros(hit.shape, bool); ap[9:18, :] = True
        amp = np.where(hit, ex.max(axis=0), 0)
        out.append((i0 + k - 1, hit[ap].sum(), hit[np.logical_not(ap)].sum(), amp[ap].sum(), amp[np.logical_not(ap)].sum()))
a = np.array(out)
np.savetxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r9/raw_jumps.csv", a, delimiter=",",
           header="int0,n_ap,n_other,dn_ap,dn_other", fmt="%d,%d,%d,%.0f,%.0f")
for lo in range(446, 892, 20):
    s = (a[:, 0] >= lo) & (a[:, 0] < lo + 20)
    print(lo, a[s, 1].mean().round(1), a[s, 2].mean().round(1), int(a[s, 3].mean()), int(a[s, 4].mean()))
