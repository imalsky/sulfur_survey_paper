import numpy as np
from astropy.io import fits
R="/scratch/imalsky/crds_cache/references/jwst/nircam/"
h=fits.open(R+"jwst_nircam_linearity_0052.fits"); c=h['COEFFS'].data; print(repr(h[0].header)[:3000])
for r in (33,34,35,36,37):
    print(r,np.nanmedian(c[:,r,400:1600],1), 'frac sd', np.nanstd(c[:,r,400:1600],1))
for x in (15000.,22000.,29000.):
    q=sum(c[k]*x**k for k in range(7))/x; print(x,np.nanmedian(q[30:40,400:1600]),'pixel sd of L/x',1.48*np.nanmedian(abs(q[30:40,400:1600]-np.nanmedian(q[30:40,400:1600]))))
    d=sum(k*c[k]*x**(k-1) for k in range(1,7)); print('   derivative',np.nanmedian(d[30:40,400:1600]),1.48*np.nanmedian(abs(d[30:40,400:1600]-np.nanmedian(d[30:40,400:1600]))))
