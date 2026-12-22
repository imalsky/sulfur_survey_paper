"""One cube of the visit (rows 140-393, all columns), times, wavelength maps, flat. usage: build.py S2DIR RECORD_CALINTS OUT"""
import glob, sys, numpy as np
from astropy.io import fits
s2,rec,out=sys.argv[1:4]; X=[];E=[];T=[]
for f in sorted(glob.glob(s2+'/*calints.fits')):
    with fits.open(f,memmap=False) as h:
        q=(h['DQ'].data[:,140:394]&1)>0; x=h['SCI'].data[:,140:394].astype('f4'); x[q]=np.nan; X.append(x); T.append(np.array(h['INT_TIMES'].data['int_mid_BJD_TDB'],float))
        wl=h['WAVELENGTH'].data[140:394]; print(f[-30:],h[0].header.get('R_FLAT'),h[1].header['BUNIT'],x.shape,flush=True)
X=np.concatenate(X); T=np.concatenate(T); np.save(out+'/cube.npy',X)
with fits.open(rec) as h: wr=h['WAVELENGTH'].data[140:394]
fl=fits.getdata('/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits',1); print('flat',fl.shape)
np.savez(out+'/aux.npz',t=T,wl=wl,wr=wr,flat=fl[140:394].astype(float)); print(X.shape,T[:2],T[-1])
