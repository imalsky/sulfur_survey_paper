"""Where do the TEATRO HAT-P-12b MIRI centres (archive 6155_2, no bin widths) sit in detector rows?

Maps: specwcs_0006 (column 36, as the CASCADe pin) and our Stage 3 wave_1d (current CRDS map).
Prints each centre's fractional row on both maps and the spacing in rows, to infer the bins.
"""
import glob

import h5py
import numpy as np
from astropy.io import fits

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
rows = [ln.split()[:5] for ln in open(W + "data/published_spectra/raw/HAT-P-12b/HAT_P_12_b_3.10993_6155_2.tbl")
        if ln.strip() and ln[0] not in "\\|"]
c = np.array([float(r[0]) for r in rows])
m6 = np.asarray(fits.getdata(W + "records/reduction_checks/baseline_miri/specwcs_0006_map.fits", "WAVELENGTH")[:, 36],
                dtype=float)
spec = glob.glob(W + "data/inhouse_reductions/HAT-P-12b_MIRI_LRS/mirimage/Stage3/*/*/*SpecData.h5")[0]
with h5py.File(spec, "r") as f:
    x = np.asarray(f["x"][()], float)
    wo = np.asarray(f["wave_1d"][()], float)
o = np.argsort(x)
x, wo = x[o], wo[o]
r6 = np.arange(len(m6), dtype=float)
ok = np.isfinite(m6) & (m6 > 0)
sel = ok & (r6 >= x[0]) & (r6 <= x[-1])
row6 = np.interp(c, m6[sel][::-1], r6[sel][::-1])
rowo = np.interp(c, wo[::-1], x[::-1])
print(" centre    row0006   d_row  rowOurs   d_row   ours_at_row0006")
for i, ci in enumerate(c):
    d6 = row6[i] - row6[i - 1] if i else np.nan
    do = rowo[i] - rowo[i - 1] if i else np.nan
    print(f"{ci:8.4f} {row6[i]:9.2f} {d6:7.2f} {rowo[i]:8.2f} {do:7.2f}   {np.interp(row6[i], x, wo):8.4f}")
print("rows 0006 frac part:", np.round(row6 % 1, 2))
print("rows ours frac part:", np.round(rowo % 1, 2))
