"""R=1e6 isothermal transmission model, integrated onto the detector columns."""
import numpy as np, sys
kB=1.380649e-16; mH=1.6735e-24; RJ=7.1492e9; RS=6.957e10
PL={"HD189733b":dict(rs=.765,rp=1.13,g=2150.,d0=.02423),"HD209458b":dict(rs=1.16,rp=1.36,g=930.,d0=.01455)}
O={k:np.load(f"opac/{k}.npz") for k in ("H2O","CO","CO2","CH4","H2S") if __import__("os").path.exists(f"opac/{k}.npz")}; NU=O["H2O"]["nu"]
def cia(T,nu):
    """HITRAN H2-H2 at the nearest temperature, cm^5 molecule^-2"""
    L=open("/home/imalsky/VULCAN_Project/vulcan-retrieval/data/opacity_cache/H2-H2_2011.cia").read().split("\n"); best=None; i=0
    while i<len(L) and L[i].strip():
        s=L[i]; n=int(s[40:47]); t=float(s[47:54])
        if float(s[20:30])<1950<4170<float(s[30:40]) and (best is None or abs(t-T)<abs(best[0]-T)): best=(t,i,n)
        i+=n+1
    a=np.array([[float(x) for x in l.split()[:2]] for l in L[best[1]+1:best[1]+1+best[2]]]); return np.interp(nu,a[:,0],a[:,1]),best[0]
def model(pl,T,X,Pcl=10.,nl=50,step=1):
    q=PL[pl]; mu=2.33+18*X.get("H2O",0)+28*X.get("CO",0); H=kB*T/(mu*mH*q['g']); P=np.logspace(1,-6.5,nl); r=q['rp']*RJ+H*np.log(1e-2/P)*1.0
    n=P*1e6/(kB*T); nu=NU[::step]; al=np.empty((nl,len(nu)),np.float32); c,tc=cia(T,nu)
    for k in range(nl): al[k]=c*n[k]**2*.74
    for sp,x in X.items():
        o=O[sp]; lp=np.log10(o['p']); t=o['t']; j=np.clip(np.searchsorted(t,T)-1,0,len(t)-2); u=np.clip((T-t[j])/(t[j+1]-t[j]),0,1)
        lx=o['lx'][:,j,::step]*(1-u)+o['lx'][:,j+1,::step]*u
        for k in range(nl):
            a=np.clip(np.log10(P[k]),lp[0],lp[-1]); m=min(np.searchsorted(lp,a,side='right')-1,len(lp)-2); w=(a-lp[m])/(lp[m+1]-lp[m])
            al[k]+=np.float32(n[k]*x)*10**(lx[m]*(1-w)+lx[m+1]*w)
    al[P>Pcl]=1e3
    # chord integral
    A=np.zeros(len(nu)); 
    for i in range(nl-1):
        s=np.sqrt(np.maximum(r[i:]**2-r[i]**2,0)); ds=np.diff(s); tau=np.zeros(len(nu),np.float32)
        for k in range(len(ds)): tau+=np.float32(ds[k])*(al[i+k]+al[i+k+1])
        A+=2*r[i]*(r[i+1]-r[i])*(1-np.exp(-tau))
    return nu,(r[0]**2+A)/(q['rs']*RS)**2,H
def cols(nu,d,w,fwhm,shift=0.):
    """integrate over columns; w column centres [um]; Gaussian LSF of fwhm [columns] plus the pixel box, by cumulative integral"""
    lam=1e4/nu[::-1]; d=d[::-1]; os=8; dw=np.gradient(w)
    x=np.arange(-20*os,(len(w)+20)*os+1)/os-.5+shift; W=np.interp(x,np.arange(len(w)),w); lo=x<0; W[lo]=w[0]+x[lo]*dw[0]; hi=x>len(w)-1; W[hi]=w[-1]+(x[hi]-len(w)+1)*dw[-1]
    C=np.concatenate([[0],np.cumsum((d[1:]+d[:-1])/2*np.diff(lam))]); c=np.interp(W,lam,C); s=np.diff(c)/np.diff(W)
    if fwhm>0:
        k=np.arange(-6*os,6*os+1); g=np.exp(-.5*(k/os/(fwhm/2.355))**2); s=np.convolve(np.pad(s,6*os,'edge'),g/g.sum(),'valid')
    return s[20*os:20*os+len(w)*os].reshape(-1,os).mean(1)
