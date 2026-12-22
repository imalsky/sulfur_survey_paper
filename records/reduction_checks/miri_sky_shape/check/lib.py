import h5py,numpy as np,glob,warnings
from astropy.io import fits
warnings.filterwarnings('ignore')
W='/home/imalsky/tmp/miri_sky_check/'
ROOT='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
ROWS=np.arange(392,139,-1); COLS=np.arange(11,60)
GAIN=fits.getdata('/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_gain_0042.fits')
if GAIN.shape[0]>416: GAIN=GAIN[528:528+416,:72]
BANDS=[(5,6),(6,7),(7,8),(8,9),(9,10),(10,11),(11,12)]
def star(t):
    p=glob.glob(f'{ROOT}{t}_MIRI_LRS/mirimage/Stage3/S3*/ap5_bg11/*SpecData.h5')[0]
    f=h5py.File(p); d=dict(med=f['medflux'][:],wl=f['wave_1d'][:],opt=np.nanmedian(f['optspec'][:],0),std=np.nanmedian(f['stdspec'][:],0),
      sky=np.nanmedian(f['skylev'][:],0),opterr=np.nanmedian(f['opterr'][:],0),ctr=int(round(np.nanmedian(f['centroid_y'][:]))),time=f['time'][:],oall=f['optspec'][:],yc=f['centroid_y'][:])
    return d
def weights(s,rn=None):
    """(49,253) weights in Stage-3 frame, as optspex.optimize: P/V over sum P^2/V, V=|S P + sky| + v0"""
    c=s['ctr']; P=np.zeros_like(s['med']); a=slice(c-5,c+6); q=np.clip(np.nan_to_num(s['med'][a]),0,None); P[a]=q/q.sum(0)
    V=np.abs(P*s['opt']+s['sky'])+(rn if rn is not None else 0)
    w=np.where(P>0,P/V,0); return w/np.nansum(w*P,0)
def bgmask(c=25,hw=11):
    i=np.arange(49); return (i<c-hw)|(i>c+hw)
def frame(a): return a[ROWS][:,COLS].T   # detector image -> (49,253)
def clipmean(a,m,thr=5):
    """row background as fitbg: mean with iterative removal beyond 5 x mean|diff|"""
    out=np.full(a.shape[1],np.nan); keep=np.zeros(a.shape,bool)
    for j in range(a.shape[1]):
        g=np.where(m&np.isfinite(a[:,j]))[0]
        while len(g)>3:
            v=a[g,j]; r=abs(v-v.mean()); s=np.mean(abs(np.diff(v-v.mean())))
            if s>0 and r.max()/s>thr: g=np.delete(g,r.argmax())
            else: break
        out[j]=a[g,j].mean(); keep[g,j]=True
    return out,keep
def excess(img,err,w,c=25,hw=11):
    """per detector row: sum w*(sky-bg), its variance, bg level"""
    a=frame(img); e=frame(err); b,k=clipmean(a,bgmask(c,hw)); r=a-b
    # fill bad pixels in the aperture by neighbours' mean residual
    bad=np.logical_not(np.isfinite(r)); 
    r=np.where(bad,np.nan,r); W_=np.where(bad,0,w); s=np.nansum(W_*np.nan_to_num(r),0)*np.nansum(w,0)/np.nansum(W_,0)
    v=np.nansum(W_**2*np.nan_to_num(e)**2,0)+np.nansum(w,0)**2*np.nansum(np.where(k,np.nan_to_num(e)**2,0),0)/k.sum(0)**2
    return s,v,b
