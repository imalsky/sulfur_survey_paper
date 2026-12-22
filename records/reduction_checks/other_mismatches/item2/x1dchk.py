import numpy as np
from astropy.io import fits
D = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/ephem_check/TOI-1130b_3385_o002/'
h = fits.open(D + 'jw03385002001_04103_00001-seg001_nrs1_x1dints.fits')
d = h['EXTRACT1D'].data
print(len(d), d['WAVELENGTH'].shape)
for i in (0, 400, 800):
    r = d[i]; w = r['WAVELENGTH']; f = r['FLUX']
    m = (w > 2.86) & (w < 3.72)
    print(i, w[:3], f[m][:5], np.isnan(f[m]).sum(), m.sum(), np.nansum(f[m]), r['MJD-AVG'], r['TDB-MID'], r['INT_NUM'], r['DQ'][m][:5])
r = d[400]; w = r['WAVELENGTH']; f = r['FLUX']; dq = r['DQ']
m = (w > 2.86) & (w < 3.72)
ff = f[m]; print('median', np.nanmedian(ff), 'min', np.nanmin(ff), 'max', np.nanmax(ff), 'neg', (ff < 0).sum(), 'dq0', (dq[m] == 0).sum(), 'dq uniq', np.unique(dq[m]))
print(np.nanpercentile(ff, [1, 5, 25, 50, 75, 95, 99]))
mm = m & np.isfinite(f) & (f > 0.2 * np.nanmedian(f)); print(mm.sum(), f[mm].sum())
