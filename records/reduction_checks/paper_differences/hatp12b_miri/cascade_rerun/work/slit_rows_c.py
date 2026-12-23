"""Slit visit -> CASCADe rows file (9 px box, sky subtracted, time-cleaned)."""
import numpy as np,slit_fit as sf
from scipy.ndimage import uniform_filter1d
d=np.load(sf.W+'/slit_img.npz')
for tag,half,sky in(('A','4.5','sky'),('N','4.5',None)):
    F=d['f'+half].copy()
    if sky: F-=uniform_filter1d(np.nan_to_num(d[sky]),9,axis=1)*d['n'+half]
    F,b=sf.clean(F); sg=1.4826*np.median(abs(np.diff(F,axis=0)),0)/1.414; sg[sg==0]=1; E=np.broadcast_to(sg,F.shape).copy(); w=d['wave'].copy(); w[:100]=np.nan; w[391:]=np.nan
    np.savez(f'{sf.W}/rows_slit{tag}.npz',flux=F,err=E,dq=np.zeros(F.shape,int),t=d['t'],pos=d['pos'],fwhm=d['wid']*2.355,wave0009=w,wave0006=w)
