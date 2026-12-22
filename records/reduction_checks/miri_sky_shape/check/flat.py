import numpy as np
from astropy.io import fits
h=fits.open('/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits'); h.info()
for k,v in h[0].header.items():
    if k not in('COMMENT',''): print(k,v)
print(h[0].header.get('HISTORY'))
f=h['SCI'].data; print(f.shape,np.nanmin(f),np.nanmax(f))
for y in range(150,395,24):
    r=np.nanmedian(f[y:y+24],0); print(y,np.round(r[8:64],4))
