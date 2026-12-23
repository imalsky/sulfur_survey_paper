"""Own fitter (vectorised) on time-binned light curves with native-cadence white noise. No import from the claim's codes."""
import numpy as np
VIS=["WASP-107b","WASP-80b","WASP-39b","HD209458b","HAT-P-12b"]; D='/scratch/imalsky/miri_err_review/'
R1=np.geomspace(5,100,21); xb=np.arange(20)*.25+5.125-7.5; KF=(-1.3,-1,-.7,-.4,.4,.7,1,1.3); blue=xb<0; red=xb>0
class V: pass
def load(v,NB=240):
    z=np.load(D+v+'.npz'); o=V(); o.v=v; t=z['t']; Y=z['Y']; o.ramp=bool(z['ramp']); o.dur=float(z['dur']); o.pe=z['pe']; o.te=z['te']; o.n=len(t)
    s=np.minimum(((t-t[0])/(np.ptp(t)*(1+1e-9))*NB).astype(int),NB-1); u=np.unique(s); s=np.searchsorted(u,s); c=np.bincount(s)
    keep=c>=.5*np.median(c); B=lambda a:np.stack([np.bincount(s,a[:,j]) for j in range(a.shape[1])],1)/c[:,None]
    o.t=(np.bincount(s,t)/c)[keep]*24; o.c=c[keep]; o.Y=B(Y)[keep]; o.q0=B(z['q0'][:,None])[keep][:,0]; o.Q=B(z['Q'])[keep]; o.fin=z['fin']
    o.t0=t[0]*24; o.m=np.median(o.c)
    f=lambda r:np.stack([z['q0'],np.ones_like(t),t-t.mean()]+([np.exp(-r*(t-t[0]))] if o.ramp else []),1)
    best=None
    for r in (R1 if o.ramp else [0]):
        q,_=np.linalg.qr(f(r)); R=Y-q@(q.T@Y); c2=(R**2).sum(0)
        best=c2 if best is None else np.minimum(best,c2)
    o.snat=np.sqrt(best/(len(t)-5)); o.sptp=1.4826*np.median(abs(np.diff(Y,axis=0)),0)/2**.5
    o.sw=o.snat/np.sqrt(o.m)
    y=Y.mean(1); cc=[((y-(lambda q:q@(q.T@y))(np.linalg.qr(f(r))[0]))**2).sum() for r in R1] if o.ramp else [0]; o.r1=R1[int(np.argmin(cc))]
    return o
def nuis(o,r,quad=False,tr=True):
    x=o.t-o.t.mean(); c=[np.ones_like(x),x]+([x**2] if quad else [])+([np.exp(-r/24*(o.t-o.t0))] if o.ramp else [])+([o.q0] if tr else [])
    return np.stack(c,1)
def setup(o,q,rates=None,**k):
    out=[]
    for r in ((R1 if rates is None else rates) if o.ramp else [0.]):
        A=np.concatenate([q[:,None],nuis(o,r,**k)],1); s=np.sqrt((A**2).mean(0)); N=np.linalg.inv((A/s).T@(A/s)); w=(N@(A/s).T)[0]/s[0]; Qr=np.linalg.qr(A)[0]
        out.append((w,N[0,0]/s[0]**2,Qr,np.linalg.slogdet(N)[1],r))
    return out
def amp(o,S,Y,sw):
    """Y (n,columns); sw per column (slot sigma). ppm amplitude and white error, rate marginalised"""
    C=[];D_=[]
    for w,v,Q,ld,r in S: D_.append(w@Y); C.append((Y**2).sum(0)-((Q.T@Y)**2).sum(0))
    D_=np.array(D_)
    if len(S)==1: return D_[0]*1e6,np.sqrt(S[0][1])*sw*1e6
    C=np.array(C)/sw**2; L=-.5*(C-C.min(0))+np.array([.5*a[3]+np.log(a[4]) for a in S])[:,None]; P=np.exp(L-L.max(0)); P/=P.sum(0)
    m=(P*D_).sum(0); vv=np.array([a[1] for a in S])[:,None]*sw**2; return m*1e6,np.sqrt((P*(vv+D_**2)).sum(0)-m**2)*1e6
def z_of(d,e,deg):
    X=np.stack([xb**k for k in range(deg+1)],1); W=1/e; Z=d*W; out=np.empty_like(Z)
    for i in np.ndindex(Z.shape[:-1]):
        q=np.linalg.qr(X*W[i][:,None])[0]; out[i]=Z[i]-q@(q.T@Z[i])
    return out
fac=lambda z,deg:np.sqrt((z**2).sum(-1)/(20-deg-1))
