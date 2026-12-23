"""Slit visit (program 6219 obs 1, 2025-03-27) from the MAST level-3 x1dints -> slit_rows.npz (flux [int,row], wave, t = BJD_TDB-2400000.5)."""
import numpy as np
from astropy.io import fits
X='/scratch/imalsky/h12_cascade/slit/'; W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/'
h=fits.open(X+'jw06219-o001_t001_miri_p750l_x1dints.fits')
T=h['INT_TIMES'].data; t=T['int_mid_BJD_TDB']; F=np.concatenate([h[i].data['FLUX'] for i in range(2,24)]); E=np.concatenate([h[i].data['FLUX_ERROR'] for i in range(2,24)]); D=np.concatenate([h[i].data['DQ'] for i in range(2,24)]); S=np.concatenate([h[i].data['SURF_BRIGHT'] for i in range(2,24)])
w=h[2].data['WAVELENGTH'][0]; o=np.argsort(w); print(F.shape,t[0],t[-1],np.diff(t).mean()*86400,w[o][[0,-1]],np.isnan(F).mean())
print('rows with DQ',np.flatnonzero((D[0]&1)>0).size)
np.savez(W+'slit_rows.npz',flux=F,err=E,dq=D,wave=w,t=t)
ok=(w>5)&(w<11)&np.isfinite(F).all(0); wl=F[:,ok].sum(1); b=wl[:1320].reshape(44,30).mean(1); print((b/b[-8:].mean()).round(5))
for lo in(5,6,7,8,9,10,11): g=(w>lo)&(w<lo+.3); print(lo,np.nanmedian(F[:,g],0)[:4]*1e6,'uJy', 'std',np.nanstd(np.diff(np.nansum(F[:,g],1)))/np.sqrt(2)/np.nanmean(np.nansum(F[:,g],1)))
