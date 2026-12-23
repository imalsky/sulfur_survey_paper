from a7 import *
from flk import *
PAR={'WASP-107b':(162,1.42,39,.44),'WASP-80b':(166,1.43,21,.04),'WASP-39b':(173,1.38,42,.31),'HD209458b':(164,1.15,35,.44),'HAT-P-12b':(154,1.79,43,.42)}   # a7.log: exchange ppm, slope; common ppm, slope
def group(w,F,edges=None):
    """20 bins x rows weight (flux fraction)"""
    e=np.arange(5,10.01,.25) if edges is None else edges; M=np.stack([np.where((w>=a)&(w<b),F,0) for a,b in zip(e[:-1],e[1:])]); return M/M.sum(1,keepdims=True)
def simrows(v,NS,rng,ex=1.,co=1.,ind=0.,prepd=None):
    """row light curves (relative flux) with measured white noise, boundary exchange and the common part, at the npz cadence of load(v)"""
    f,F,W,D,w,X,fl,o1=prepd; o=load(v); A,al,B,be=PAR[v]; dt=np.median(np.diff(o.h)); n=o.n; nr=len(w); dt1=np.median(np.diff(o1.h))
    L=np.linalg.cholesky(W)*1e-6/np.sqrt(2*dt1)/np.sqrt(o.nb)          # one-sided PSD W (ppm^2 h) -> sample variance W/(2 dt)
    for s in range(NS):
        e=rng.standard_normal((n,nr))@L.T
        if ex: e+=ex*sim1f(n,dt,A*1e-6,al,D.shape[1],rng,4)@D.T
        if ind: e+=sim1f(n,dt,ind*1e-6,1.,nr,rng,4)
        if co: k=np.exp(-abs(np.subtract.outer(w,w))); e+=co*sim1f(n,dt,B*1e-6,be,nr,rng,4)@np.linalg.cholesky(k+1e-9*np.eye(nr)).T
        yield e
