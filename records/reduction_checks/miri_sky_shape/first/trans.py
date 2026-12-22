"""Transit test of the extra light under the trace, WASP-39b calints. Constant light does not dim: transit amplitude of column c, A(c) = d (P(c) - k e(c)), P = out-of-transit profile above the side mean, e = L s (blank sky). k = 1: there at full size; 0: not there. Joint over rows of a band, d free per band. Null and unit checks: k fitted after adding known constant light e to the data (must rise by 1)."""
import sys,glob; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py; from astropy.io import fits; from scipy.ndimage import median_filter
from mirilib import transit
from lcfit5 import orbit
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; T="data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/"; o=orbit("W39"); u=(.08,.10)
f=sorted(glob.glob(B+"s12/"+T+"Stage2/S2_*/*calints.fits")) or sorted(glob.glob(B+"s12/"+T+"Stage2/S2_*/*/*calints.fits")); X=[]
for q in f:
    with fits.open(q,memmap=False) as h: x=h["SCI"].data[:,200:394].astype(np.float32); x[(h["DQ"].data[:,200:394]&1)>0]=np.nan; X.append(x)
X=np.concatenate(X); h=h5py.File(glob.glob(B+"a/"+T+"Stage3/S3_*/ap5_bg11/*SpecData.h5")[0]); t=h["time"][:].astype(float); wl=np.full(416,np.nan); wl[h["x"][:].astype(int)]=h["wave_1d"][:]; W=wl[200:394]
c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61)); s={"obs 2":np.load(B+"shape_b.npz")["s"][200:394],"5 others":np.load(B+"shape_b2.npz")["s"][200:394]}
BADP=np.isnan(X).mean(0)>.1; print("bad pixels dropped",BADP[:,26:47].sum(),"in the side columns",BADP[:,BG].sum())
for r in range(X.shape[1]):
    y=X[:,r]; md=median_filter(np.nan_to_num(y),size=(21,1),mode="nearest"); d=y-md; bad=np.logical_not(abs(d)<=4.5*1.4826*np.nanmedian(abs(d),0)); X[:,r]=np.where(bad,md,y)
X[:,BADP]=np.nan  # before the side mean: zero-filled dead pixels in the side columns had made about 1 pct of false steady light
X=X-np.nanmean(X[:,:,BG],2)[:,:,None]; 
keep=(t-t[0])*86400>=144; tk=t[keep]; Y=X[keep]; n=len(tk); r1=o["r1"] or 30.; tz=tk-tk.mean(); Tm=transit(tk,o,u,o["rp"]); D=(1-Tm)/o["rp"]**2; A=np.column_stack([D,np.ones(n),tz,np.exp(-r1*(tk-tk[0]))]); H=np.linalg.pinv(A); L=np.load(B+"shape_b.npz")["L"][200:394]
rng=np.random.default_rng(6); Lb=75; NB=300
def run(IN,bands):
    for nm,S in s.items():
        E=(S*L[:,None]); tot=[]; line="%-9s cols %d-%d:"%(nm,c[IN][0],c[IN][-1])
        for lo,hi in bands:
            R=np.where((W>=lo)&(W<hi))[0]; y=Y[:,R][:,:,IN].reshape(n,-1).astype(float); co=H@y; amp=-co[0]; P=co[1]+0*amp; e=E[R][:,IN].ravel(); g=np.isfinite(amp)&np.isfinite(P)&np.logical_not(BADP[R][:,IN].ravel()); amp,P,e,y,cc=amp[g],P[g],e[g],y[:,g],co[:,g]
            res=y-A@cc; v=res.var(0); Q=np.column_stack([P,-e]); G=np.linalg.solve((Q/v[:,None]).T@Q,(Q/v[:,None]).T); q=G@amp; dl=G@(-(H[0]@res*0)[:,None]*1.).squeeze() if False else None
            z=res@G.T; z=z-z.mean(0); bs=np.array([-(H[0][:,None]*z[j]).sum(0) for j in (np.concatenate([np.arange(a,a+Lb) for a in rng.integers(0,n-Lb+1,n//Lb+1)])[:n] for _ in range(NB))]); k=q[1]/q[0]; ek=(bs[:,1]/q[0]-k*bs[:,0]/q[0]).std()
            Q2=np.column_stack([P+e,-e]); G2=np.linalg.solve((Q2/v[:,None]).T@Q2,(Q2/v[:,None]).T); q2=G2@amp; tot.append((k,ek)); line+=" | %g-%g k %+.2f+-%.2f (inj %+.2f) d %.0f"%(lo,hi,k,ek,q2[1]/q2[0]-k,q[0]*1e6)
        a=np.array(tot); w=1/a[:,1]**2; print(line,"| mean k %.2f +- %.2f chi2 %.1f/%d"%((a[:,0]*w).sum()/w.sum(),w.sum()**-.5,(((a[:,0]-(a[:,0]*w).sum()/w.sum())**2)*w).sum(),len(a)-1))
X=None
BA=[(5,6),(6,7),(7,8),(8,9),(9,10)]
for a,b in ((31,41),(28,44),(26,46)): run((c>=a)&(c<=b),BA)
