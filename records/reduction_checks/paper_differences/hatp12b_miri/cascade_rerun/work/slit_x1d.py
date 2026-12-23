import numpy as np
from astropy.io import fits
X='/scratch/imalsky/h12_cascade/slit/'
h=fits.open(X+'jw06219-o001_t001_miri_p750l_x1dints.fits'); h.info()
p=h[0].header
for k in('CAL_VER','CRDS_CTX','NGROUPS','NINTS','EFFINTTM','TARGPROP','DATE-BEG','SUBARRAY','S_WCS','S_BKDSUB','S_FLAT','S_LINEAR','R_SPCWCS','R_LINEAR','R_WAVCOR','R_PIXREP','S_PXREPL','S_REFPIX','S_CLNFNS'): print(k,p.get(k))
for e in h[1:4]:
    print(e.name,e.header.get('NAXIS2')); 
    if e.columns is not None: print(e.columns.names,[c.format for c in e.columns][:12])
    print({k:e.header.get(k) for k in('EXTRXSTR','EXTRXSTP','EXTRYSTR','EXTRYSTP','SRCTYPE','SPORDER')})
