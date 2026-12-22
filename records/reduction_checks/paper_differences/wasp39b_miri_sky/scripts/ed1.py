import glob, sys, numpy as np
from astropy.io import fits
Z=sys.argv[1]; S2=sys.argv[2]; np.set_printoptions(linewidth=220,precision=3,suppress=True)
D=Z+'/ExtendedFigure1_BackgroundModeling_Subtraction/'
A={k:(np.load(D+k+'_science.npy').astype(float),np.load(D+k+'_bkd.npy').astype(float)) for k in('Eureka!','SPARTA','Tiberius')}
with fits.open(glob.glob(D+'*calints.fits')[0]) as h: cal=h['SCI'].data.astype(float); dq=h['DQ'].data; print(cal.shape,h[0].header['CAL_VER'],h[0].header['CRDS_CTX'],h[1].header['BUNIT'],h[0].header['NGROUPS'],{k:v for k,v in h[0].header.items() if k.startswith('S_') and v in('COMPLETE','SKIPPED')},h[0].header.get('R_FLAT'))
with fits.open(glob.glob(S2+'/*seg002*calints.fits')[0]) as h: our=np.nanmedian(np.where(h['DQ'].data&1,np.nan,h['SCI'].data.astype(float)),0); 
rec=np.nanmedian(np.where(dq&1,np.nan,cal),0)
for k,(s,b) in A.items():
    print('==',k,s.shape,'sci+bkd rows; bkd std along columns / mean at 3 rows')
    f=s+b
    if k=='Eureka!': 
        for j in(20,60,120,200,240): print(j,'bkd cols',b[[0,5,20,25,30,45,48],j],'sci',s[::4,j])
    else:
        for r in(160,200,250,300,350,390): print(r,'bkd',b[r,[5,10,12,14,20,24,30,36,42,48,58,61,65]],'\n    sci',s[r,8:64:3])
print('rec cal rows',[(r,rec[r,8:64:3]) for r in(250,350)]); print('our',[(r,our[r,8:64:3]) for r in(250,350)])
