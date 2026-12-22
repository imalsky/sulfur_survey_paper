"""trans.py for any visit from its public calints. usage: transv.py TAG. Sky light e = L*s with s from all blank skies at the visit's own sky level and ramp length (static part + a fixed count offset per ramp)."""
import sys,glob,json; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py; from astropy.io import fits; from scipy.ndimage import median_filter
from mirilib import transit
from lcfit5 import orbit
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; tag=sys.argv[1]; V={"H12":"HAT-P-12b","W39":"WASP-39b","W107":"WASP-107b","W80":"WASP-80b"}[tag]; o=orbit(tag); u=(.08,.10); NOT=np.logical_not
z=np.load(B+tag+"_cal.npz"); X,t=z["X"],z["t"]; h=h5py.File(sorted(glob.glob(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/{V}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]); ts=h["time"][:].astype(float); assert len(ts)==len(t),(len(ts),len(t)); print(tag,"n",len(t),"max time difference from our Stage 3 (s) %.2f"%(abs((ts-ts[0])-(t-t[0])).max()*86400)); t=ts
wl=np.full(416,np.nan); wl[h["x"][:].astype(int)]=h["wave_1d"][:]; W=wl[200:394]; c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61))
BADP=np.isnan(X).mean(0)>.1
for r in range(X.shape[1]):
    y=X[:,r]; md=median_filter(np.nan_to_num(y),size=(21,1),mode="nearest"); d=y-md; bad=NOT(abs(d)<=4.5*1.4826*np.nanmedian(abs(d),0)); X[:,r]=np.where(bad,md,y)
X[:,BADP]=np.nan; L=np.nanmean(np.nanmean(X,0)[:,BG],1); X=X-np.nanmean(X[:,:,BG],2)[:,:,None]
fl=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1).astype(float); fl=np.where(np.isfinite(fl)&(fl>0),fl,1)
J=[d for d in json.load(open(B+"blank/res.json")) if "KELT" not in d["target"] and "ZZ" not in d["target"]]; Z=np.load(B+"blank/mean.npz"); TT=np.array([d["tint"] for d in J]); IB=np.array([Z[d["file"]]/fl for d in J])[:,200:394]; LB=np.nanmean(IB[:,:,BG],2); wq=np.sqrt(np.minimum(TT/16,1))
mt=np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39drop/"+tag+"_meta.npz"); r_=mt["ramp"].astype(float); n_=len(r_); a_=max(1,n_//5); TV=n_*float(mt["tg"]); raw=np.nanmean(((r_[n_-2]-r_[a_])/((n_-2-a_)*float(mt["tg"])))[:,BG],1)   # DN/s, rows 180-329
rate=np.empty(194); rate[:130]=raw[20:150]; sk=np.nanmedian(LB,0); q=np.arange(80,130); rate[130:]=sk[130:]*np.median(rate[q]/sk[q])
s=np.zeros((194,72))
for r in range(194):
    a=slice(max(0,r-10),r+11); y=np.nanmean(IB[:,a]/LB[:,a][:,:,None],1)-1; y=np.where(np.isfinite(y),y,0); x=1/(LB[:,a].mean(1)*TT); g=np.linalg.lstsq(np.column_stack([np.ones(len(J)),x])*wq[:,None],y*wq[:,None],rcond=None)[0]; s[r]=g[0]+g[1]/(rate[r]*TV)
keep=(t-t[0])*86400>=(144 if tag=="W39" else 1800)
for a,b in o["spots"]: keep&=NOT((t>=a)&(t<=b))
tk=t[keep]; Y=X[keep]; del X; n=len(tk); r1=o["r1"] or 30.; tz=tk-tk.mean(); D=(1-transit(tk,o,u,o["rp"]))/o["rp"]**2; A=np.column_stack([D,np.ones(n),tz,np.exp(-r1*(tk-tk[0]))]); H=np.linalg.pinv(A)
rng=np.random.default_rng(6); Lb=max(10,int(round(1200/np.median(np.diff(tk*86400))))); IDX=[np.concatenate([np.arange(a,a+Lb) for a in rng.integers(0,n-Lb+1,n//Lb+1)])[:n] for _ in range(300)]; E=s*L[:,None]
print("with a charge-spreading term: A = d (P - k e) + q lap(P (P + L)); zero-sum, one free size per band")
for IN in ((c>=31)&(c<=41),(c>=28)&(c<=44)):
    tot=[]; line="%s cols %d-%d:"%(tag,c[IN][0],c[IN][-1])
    for lo,hi in ((5,6),(6,7),(7,8),(8,9),(9,10)):
        R=np.where((W>=lo)&(W<hi))[0]; full=np.nan_to_num(Y[:,R].astype(float)); Pf=np.tensordot(H[1],full,axes=(0,0)); S_=Pf*(Pf+L[R][:,None]); LQ=np.zeros_like(S_); LQ[:,1:-1]=S_[:,2:]-2*S_[:,1:-1]+S_[:,:-2]; bn=BADP[R]; bn=bn|np.roll(bn,1,1)|np.roll(bn,-1,1); g=NOT(bn[:,IN].ravel()); y=full[:,:,IN].reshape(n,-1)[:,g]; e=E[R][:,IN].ravel()[g]; lq=LQ[:,IN].ravel()[g]; lq=lq/abs(lq).max()*Pf.max(); co=H@y; amp=-co[0]; P=co[1]; res=y-A@co; v=res.var(0); Q=np.column_stack([P,-e,lq]); G=np.linalg.solve((Q/v[:,None]).T@Q,(Q/v[:,None]).T); q=G@amp; zz=res@G.T; zz-=zz.mean(0); bs=np.array([-(H[0][:,None]*zz[j]).sum(0) for j in IDX]); k=q[1]/q[0]; tot.append((k,((bs[:,1]-k*bs[:,0])/q[0]).std())); line+=" | %g-%g %+.2f+-%.2f q/err %+.1f"%(lo,hi,*tot[-1],q[2]/bs[:,2].std())
    a=np.array(tot); w=1/a[:,1]**2; mk=(a[:,0]*w).sum()/w.sum(); print(line,"| 5-10 um mean k %.2f +- %.2f chi2 %.1f/4"%(mk,w.sum()**-.5,((a[:,0]-mk)**2*w).sum()))
