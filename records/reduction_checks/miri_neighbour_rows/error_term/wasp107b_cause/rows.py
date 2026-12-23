from lib import *
from scipy.ndimage import median_filter
T='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
def rows(v,o=None):
    """row light curves (optimal), aligned to the npz times, 5 sigma outliers -> running median; sorted by row"""
    o=o or load(v,1); f=h5py.File(glob.glob(T+v+'_MIRI_LRS/mirimage/Stage3/S3_*/ap*/*SpecData.h5')[0]); t=f['time'][:].astype(float); k=np.searchsorted(t,o.t); k=np.minimum(k,len(t)-1)
    k=np.array([np.argmin(abs(t-x)) if abs(t[i]-x)>1e-7 else i for i,x in zip(k,o.t)]); assert abs(t[k]-o.t).max()<1e-6
    x=f['x'][:]; s=np.argsort(x); r=O(); r.x=x[s]; r.w=f['wave_1d'][:][s].astype(float); r.idx=k
    def get(nm):
        F=f[nm][:][k][:,s].astype(float); m=f['optmask'][:][k][:,s]!=0; F[m]=np.nan; med=np.nanmedian(F,0); 
        G=np.where(np.isfinite(F),F,med); mm=median_filter(G,(21,1),mode='nearest'); sg=1.4826*np.nanmedian(abs(np.diff(F,axis=0)),0)/2**.5
        bad=~(abs(F-mm)<5*sg); return np.where(bad,mm,F),bad
    r.F,r.bad=get('optspec'); r.S,r.sbad=get('stdspec'); r.sky=f['skylev'][:][k][:,s].astype(float); r.cy=f['centroid_y'][:][k]; r.sy=f['centroid_sy'][:][k]; r.err=np.median(f['opterr'][:][k][:,s].astype(float),0)
    r.o=o; r.t=t; r.cy_all=f['centroid_y'][:]; r.sy_all=f['centroid_sy'][:]; r.k=k; return r
def low(o,Y,nt,ramps=(20,60)):
    """residual to transit+line+ramps, averaged in nt blocks; and white sigma of a block"""
    h=o.h; A=np.stack([o.q0,np.ones(o.n),h-h.mean()]+([np.exp(-r/24*h) for r in ramps] if o.ramp else []),1); q=np.linalg.qr(A)[0]; R=Y-q@(q.T@Y); m=o.n//nt; B=R[:m*nt].reshape(nt,m,-1).mean(1); s=np.std(np.diff(Y,axis=0),axis=0)/2**.5/m**.5
    return B,s,R
