"""HAT-P-1b NRS2: extraction-window test. Box windows of half-width 1-5 centred DY rows off the trace, from Stage 2 calints
(no flat); each published bin fitted by least squares with our orbit and limb darkening.
usage: win2.py S2DIR OUT.csv NPROC   (background variants at half-width 3)"""
import sys,glob,h5py,numpy as np,pandas as pd
from multiprocessing import Pool
from astropy.io import fits
from scipy.ndimage import median_filter
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl
S2,OUT,NP=sys.argv[1],sys.argv[2],int(sys.argv[3])
X0,X1,Y0,Y1=5,2040,1,30; BG=8
sci,dq=[],[]
for f in sorted(glob.glob(f"{S2}/*calints.fits")):
    with fits.open(f) as h: sci.append(h["SCI"].data[:,Y0:Y1,X0:X1].astype(float)); dq.append(h["DQ"].data[:,Y0:Y1,X0:X1])
sci=np.concatenate(sci); good=np.logical_not((np.concatenate(dq)&1).astype(bool))&np.isfinite(sci)
lc=fl.load(); assert len(lc["t"])==len(sci),(len(lc["t"]),len(sci))
with h5py.File(glob.glob(fl.TOP+"/nrs2/Stage3/S3_2026-12-18*/ap4_bg8/*SpecData.h5")[0]) as h: wave=h["wave_1d"][:].astype(float)
n,ny,nx=sci.shape; rows=np.arange(ny,dtype=float)[:,None]; cols=np.arange(nx)
med=np.nanmedian(np.where(good,sci,np.nan),0); pk=np.nanargmax(np.nan_to_num(med,nan=-np.inf),0)
mm=np.where(np.abs(rows-pk)<=3,np.clip(np.nan_to_num(med),0,None),0); fx=mm.sum(0); cen=(mm*rows).sum(0)/fx; ok=fx>np.percentile(fx,20)
yc=np.polyval(np.polyfit(cols[ok],cen[ok],4,w=np.sqrt(fx[ok])),cols)
D0=rows-yc
MODES={"far8":np.abs(D0)>8,"none":None,"near4_7":(np.abs(D0)>3.5)&(np.abs(D0)<7.5),"near5_8":(np.abs(D0)>4.5)&(np.abs(D0)<8.5),"up8":D0>8,"down8":D0<-8,"up4":(D0>4)&(D0<9),"down4":(D0<-4)&(D0>-9),"far12":np.abs(D0)>12}
raw=sci; w0=np.clip(np.minimum(rows+.5,np.rint(yc)+3.5)-np.maximum(rows-.5,np.rint(yc)-3.5),0,1)
def one(mode):
    m=MODES[mode]; out=np.empty((n,nx)); q=raw.copy()
    if m is not None:
        for i in range(n): q[i]-=np.nan_to_num(np.nanmedian(np.where(m&good[i],raw[i],np.nan),0))
    prof=np.clip(np.nan_to_num(np.nanmedian(np.where(good,q,np.nan),0)),0,None); pw=(prof*w0).sum(0)
    for i in range(n): g=good[i]; out[i]=np.where(g,q[i]*w0,0).sum(0)*pw/(prof*w0*g).sum(0)
    z=median_filter(out,(11,1)); r=out-z; s=1.4826*np.nanmedian(np.abs(r),0); out[np.abs(r)>6*s]=np.nan
    return np.where(np.isfinite(out),out,z)
lo,hi=lc["wave_low"],lc["wave_hi"]
S={(3,0,m):one(m) for m in MODES}
def fit(a):
    key,ch=a; m=(wave>=lo[max(ch,0)])&(wave<hi[ch]); u=lc["ld_quad"][ch] if ch>=0 else np.ravel(lc["ld_quad_white"])[:2]
    f=np.nansum(S[key][:,m],1); f/=np.median(f); e=np.full(n,np.std(np.diff(f))/2**.5)
    v=fl.Fitter({"t":lc["t"],"flux":f[None],"err":e[None]},0,u).fit(); return *key,ch,v["rp"]**2*1e6,2*v["rp"]*v["rp_err"]*1e6
with Pool(NP) as p: R=p.map(fit,[(k,c) for k in S for c in range(-1,len(lo))],chunksize=8)
pd.DataFrame(R,columns=["hw","dy","kind","ch","d","e"]).to_csv(OUT,index=False)
