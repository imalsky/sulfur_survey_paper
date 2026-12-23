"""The right depth error of an n-row bin, two ways that never use the measured depths or a published spectrum.
A) noise covariance: structure function S(lag) of (group of n rows)/(smooth of 31 rows), out-of-transit times only, put through the least-squares
   weights of the production model (ramp rate at its fitted value): var = -sum w_i w_j S(|i-j|).
B) a second transit-shaped dip fitted at other times with the ramp rate FREE (21 values, 5-100 per day, marginalised), its scatter over all groups.
C) for comparison the scatter of the real transit depths about the smooth spectrum."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; from scipy.signal import savgol_filter; from multiprocessing import Pool
def prep(v):
    L=load(v); k=L["keep"]; t=L["t"][k]; rows=np.arange(260,392); ii=[int(np.flatnonzero(L["x"]==r)[0]) for r in rows]; f=np.where(L["optmask"],np.nan,L["opt"])[k][:,ii]
    s=1.4826*np.nanmedian(abs(np.diff(f,axis=0)),0)/2**.5; m=pd.DataFrame(f).rolling(21,center=True,min_periods=5).median().to_numpy(); f=np.where(np.logical_or(abs(f-m)>5*s,np.logical_not(np.isfinite(f))),m,f)
    f[:,rows==352]=0.5*(f[:,rows==351]+f[:,rows==353]); return L,t,rows,f
def weights(L,t,sh,D0,r1grid=R1):
    """least-squares weight vectors (one per r1) of the dip at shift sh; if sh, the real transit is in the model too"""
    q0=shape(L,6.9,t,D0)[0]; tt=t-t.mean(); ts=t-t[0]; out=[]; qs=shape(L,6.9,t,D0,shift=sh)[0]
    for r1 in (r1grid if L["ramp"] else [None]):
        A=np.stack([qs]+([q0] if sh else [])+[np.ones_like(t),tt]+([np.exp(-r1*ts)] if L["ramp"] else []),1); N=np.linalg.inv(A.T@A); out.append((A,N,-(N@A.T)[0]*-1))
    return out,q0
def amp(Y,W_,r1grid=R1):
    """amplitude (ppm of the star) and white error for the columns of Y, rate marginalised"""
    n=len(Y); D=[];C=[];V=[];G=[]
    for A,N,w in W_:
        b=N@(A.T@Y); r=Y-A@b; C.append((r**2).sum(0)); D.append(b[0]); V.append(N[0,0]); G.append(np.linalg.slogdet(N)[1])
    C=np.array(C);D=np.array(D);s2=C.min(0)/(n-A.shape[1]-1); 
    if len(W_)==1: return -D[0]*-1*1e6,np.sqrt(V[0]*s2)*1e6
    lw=-0.5*(C-C.min(0))/s2+0.5*np.array(G)[:,None]+np.log(r1grid)[:,None]; p=np.exp(lw-lw.max(0)); p/=p.sum(0); m=(p*D).sum(0); return m*1e6,np.sqrt((p*(np.array(V)[:,None]*s2+D**2)).sum(0)-m**2)*1e6
def job(v):
    L,t,rows,f=prep(v); o=[]; D0=np.median(L["prod"][:,0])*1e-6; dur=None; q0=shape(L,6.9,t,D0)[0]; q0=q0/q0.max(); dt=np.median(np.diff(t)); dur=np.ptp(t[q0>.01]); oot=q0<.001
    W0,_=weights(L,t,0,D0); r1m=np.nanmedian([np.nan]) if False else None
    fr=f/np.median(f,0); com=np.log(fr); hp=com-savgol_filter(com,31,2,axis=1)
    for n in (1,2,3,4,6):
        g=np.stack([hp[:,i:i+n].mean(1) for i in range(0,len(rows)-n+1)],1)[:,6:-6]
        wh=np.sqrt(0.5*np.mean(np.diff(g,axis=0)**2,0))
        # structure function on out-of-transit pairs, lags binned
        nb=max(1,int(round(3/(dt*1440)))); m=len(t)//nb; gb=g[:m*nb].reshape(m,nb,-1).mean(1); ob=oot[:m*nb].reshape(m,nb).all(1); S=np.full(m,np.nan)
        for l in range(1,m):
            z=ob[l:]&ob[:-l]
            if z.sum()>=5: S[l]=0.5*np.mean((gb[l:]-gb[:-l])[z]**2)
        lag=np.arange(m); ok=np.isfinite(S); Sx=np.interp(lag,lag[ok],S[ok]); Sx=pd.Series(Sx).rolling(5,center=True,min_periods=1).mean().to_numpy().copy(); Sx[0]=0
        # weights of the transit depth at the rate that fits the white light best, on the 3-min grid
        tb=t[:m*nb].reshape(m,nb).mean(1); r1w=None
        if L["ramp"]:
            ww=amp(com.mean(1)[:,None],W0); c=[((com.mean(1)-A@(N@(A.T@com.mean(1))))**2).sum() for A,N,_ in W0]; r1w=[R1[int(np.argmin(c))]]
        wb,_=weights(L,tb,0,D0,r1w or [None]); A,N,_=wb[0]; w=(N@A.T)[0]; T=Sx[abs(lag[:,None]-lag[None])]; vA=np.sqrt(max(0,-(w@T@w)))*1e6; vW=np.sqrt((w@w)*np.mean(wh**2)/nb)*1e6
        d,e=amp(g,W0); ex=lambda d,e: np.sqrt(np.mean((d-np.median(d))**2)); fk=[]
        for kf in (-1.3,-1,-.7,-.4,.4,.7,1,1.3):
            qs=shape(L,6.9,t,D0,shift=kf*dur)[0]; 
            if (qs>.5*qs.max()).sum()>.35*(q0>.5).sum() if qs.max()>0 else False:
                Wk,_=weights(L,t,kf*dur,D0); a,b=amp(g,Wk); fk.append((kf,ex(a,b),np.median(b)))
        o.append(f"{v:10s} n={n}: white {vW:4.0f}; fit error {np.median(e):4.0f}; A) covariance {vA:4.0f} = {vA/vW:.2f} x white, {vA/np.median(e):.2f} x fit; C) real transit scatter {ex(d,e):4.0f} = {ex(d,e)/np.median(e):.2f} x; B) fakes, free ramp: "+", ".join(f"{k:+.1f}T {a:.0f}/{b:.0f}={a/b:.2f}" for k,a,b in fk)+f"; median {np.median([a/b for _,a,b in fk]):.2f}")
    return "\n".join(o)
if __name__=="__main__":
    with Pool(2) as p:
        for s in p.imap(job,VISITS): print(s,flush=True)
