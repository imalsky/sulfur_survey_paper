import numpy as np, h5py, glob
from astropy.io import fits
B='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/item3'
f=h5py.File(B+'/data/w96b/Stage3/S3_2026-12-21_w96b_run1/ap17_bg22/S3_w96b_ap17_bg22_SpecData.h5')
tr=np.array(f['trace']); x=np.array(f['x']); y=np.array(f['y'])
print('x',x[:3],x[-3:],'y',y[:3],y[-3:]); print('trace o1',tr[::300,0],'o2',tr[::300,1])
fn=sorted(glob.glob(B+'/data/w96b/Stage2/*/*seg001*calints.fits'))[0]
h=fits.open(fn); print([ (e.name,e.data.shape if e.data is not None else None) for e in h])
sci=h['SCI'].data; print(sci.shape, np.nanmedian(sci[0]))
med=np.nanmedian(sci,0); np.save(B+'/med_seg1.npy',med)
w=np.array(f['wave_1d'])
for lam in (1.0,2.0,2.5):
    i=np.argmin(abs(w[:,0]-lam)); xi=x[i]; print('lam',lam,'x',xi,'trace',tr[i,0])
    col=med[:,xi]; print(' col rows 0..255 sample:',np.round(col[::8],1))
