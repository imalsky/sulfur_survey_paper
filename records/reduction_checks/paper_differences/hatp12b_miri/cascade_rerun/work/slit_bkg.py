import numpy as np
from astropy.io import fits
X='/scratch/imalsky/h12_cascade/slit/'; f=X+'jw06219001001_04103_00001-seg010_mirimage_rateints.fits'
h=fits.open(f,memmap=True); h.info(); d=h['SCI'].section[0:60:3,0:400,280:380].astype(float); q=0
m=np.nanmedian(d,0)
r=np.load('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/slit_rows.npz'); print('x1d wave len',r['wave'].shape,r['wave'][[0,100,200,300,386]])
np.set_printoptions(linewidth=230,suppress=True,precision=1)
print('cols',np.arange(280,380)[::4])
for row in(60,100,130,160,200,240,280,320,340,360,375,385): print(row,np.round(np.nanmedian(m[row-3:row+4],0)[::2],1))
print('---- cols 300..346')
w=np.full(400,np.nan); w[8:8+387]=r['wave'][:387]
for row in range(60,200,12): 
    v=np.nanmedian(m[row-5:row+6],0); print(row,round(w[row],2),np.round(v[20:67:1],1))
