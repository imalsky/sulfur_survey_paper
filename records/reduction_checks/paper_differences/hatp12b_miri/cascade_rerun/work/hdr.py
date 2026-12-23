import sys
from astropy.io import fits
import numpy as np
W=sys.argv[1]
for s in (1,2,8):
    h=fits.open(f'{W}/dl/rate/jw01281001001_04103_00001-seg00{s}_mirimage_rateints.fits')
    p=h[0].header
    if s==1:
        for k in ('CAL_VER','CRDS_CTX','NGROUPS','NINTS','TGROUP','TFRAME','EFFINTTM','SUBARRAY','READPATT','R_LINEAR','R_RSCD','R_DARK','R_RESET','R_GAIN','S_RSCD','S_EMICOR','S_REFPIX','S_PHOTOM','R_READNO','S_FRSTFR','S_LASTFR','S_CLNFNS','DATE-BEG','R_EMICOR'):
            print(k,p.get(k))
    print(s,p['INTSTART'],p['INTEND'],h['SCI'].data.shape,[x.name for x in h])
    d=h['SCI'].data; print(np.nanmedian(d,axis=0)[[150,250,350,380]][:,28:45].round(0))
