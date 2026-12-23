import os,sys
os.environ['CRDS_PATH']='/scratch/imalsky/crds_cache'; os.environ['CRDS_SERVER_URL']='https://jwst-crds.stsci.edu'; os.environ['CRDS_CONTEXT']='jwst_1535.pmap'
import numpy as np
from jwst.assign_wcs import AssignWcsStep
W=sys.argv[1]
f=f'{W}/dl/rate/jw01281001001_04103_00001-seg001_mirimage_rateints.fits'
out={}
for n in ('0006','0009'):
    m=AssignWcsStep.call(f,override_specwcs=f'/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_specwcs_{n}.fits',save_results=False)
    y,x=np.mgrid[:416,:72]
    ra,dec,lam=m.meta.wcs(x,y)
    out['w'+n]=lam
    print(n,[(r,np.round(lam[r,[30,36,42]],4).tolist()) for r in (20,100,143,250,350,385,392,398)])
np.savez(f'{W}/work/wavemaps.npz',**out)
