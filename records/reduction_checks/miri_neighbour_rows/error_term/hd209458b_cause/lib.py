"""Shared loader: the prepared 20-bin light curves plus centroid, width, sky from Stage 3, aligned in time."""
import numpy as np, h5py, glob
from scipy.ndimage import median_filter
VIS=['WASP-107b','WASP-80b','WASP-39b','HD209458b','HAT-P-12b']
P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
R1=np.geomspace(5,100,21)
def bins(v):
    z=np.load('/scratch/imalsky/miri_err_review/'+v+'.npz'); return {k:z[k] for k in z.files}
def s3(v,keys=('time','centroid_y','centroid_sy','skylev','wave_1d','x')):
    f=glob.glob(P+v+'_MIRI_LRS/mirimage/Stage3/S3_*/ap*/S3_*_SpecData.h5'); assert len(f)==1
    with h5py.File(f[0]) as h: return {k:h[k][:] for k in keys}
def s3a(v):
    """centroids and sky on the cadence of bins(v)"""
    d=s3(v); b=bins(v); i=np.searchsorted(d['time'],b['t']-1e-7); assert np.allclose(d['time'][i],b['t'],atol=1e-8)
    return dict(i=i,cy=d['centroid_y'][i],sy=d['centroid_sy'][i],sky=d['skylev'][i],x=d['x'],w=d['wave_1d'])
def base(v,b,tr=True,poly=1):
    """linear design; ramp visits: exponentials on a coarse rate grid span the ramp"""
    t=b['t']; x=(t-t.mean())/np.ptp(t); c=[np.ones_like(x)]+[x**k for k in range(1,poly+1)]+([b['q0']] if tr else [])
    if b['ramp']: c+=[np.exp(-r*(t-t[0])) for r in (5,20,100)]
    return np.stack(c,1)
def resid(A,Y):
    q=np.linalg.qr(A/np.sqrt((A**2).mean(0)))[0]; return Y-q@(q.T@Y)
def sptp(Y): return 1.4826*np.median(abs(np.diff(Y,axis=0)),0)/2**.5
def clean(a,k=8):
    a=np.array(a,float); s=1.4826*np.nanmedian(abs(np.diff(a)))/2**.5
    f=median_filter(np.nan_to_num(a,nan=np.nanmedian(a)),21); bad=np.logical_or(np.isnan(a),abs(a-f)>k*s); a[bad]=f[bad]; return a
