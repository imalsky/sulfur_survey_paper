"""Paired moving-block bootstrap of depth differences between reductions of one visit.
Each light curve is fitted by least squares; the fit is linear about its optimum, so a residual bootstrap needs only
d* = d + sum_i H_i r*_i with the same resampled integrations in every channel and in both reductions."""
import numpy as np, batman
def transit(t,o,u,rp):
    q=batman.TransitParams(); q.t0,q.per,q.a,q.inc,q.ecc,q.w=o["t0"],o["per"],o["a"],o["inc"],o.get("ecc",0.),o.get("w",90.)
    q.rp,q.limb_dark,q.u=rp,"quadratic",list(u); return batman.TransitModel(q,t).light_curve(q)
def fit(t,f,e,bad,o,u,quad=False,iters=10):
    """Gauss-Newton on depth with a polynomial baseline; returns depth, influence row H, residual (0 where masked)."""
    g=np.logical_not(bad)&np.isfinite(f)&np.isfinite(e)&(e>0); med=np.median(f[g]); y=np.where(g,f/med,0); w=np.where(g,(med/np.where(g,e,1))**2,0); w=w/w.max()
    tm=t-t[g].mean(); B=np.vstack([np.ones_like(tm),tm]+([tm**2] if quad else [])).T; d=.021; c=np.r_[1.,np.zeros(B.shape[1]-1)]
    for _ in range(iters):
        T=transit(t,o,u,np.sqrt(d)); h=1e-5; dT=(transit(t,o,u,np.sqrt(d+h))-transit(t,o,u,np.sqrt(d-h)))/(2*h)
        base=B@c; A=np.c_[dT*base,B*T[:,None]]; r=np.where(g,y-T*base,0); N=np.linalg.inv((A*w[:,None]).T@A); s=N@((A*w[:,None]).T@r); d+=s[0]; c+=s[1:]
        if abs(s[0])<1e-10: break
    T=transit(t,o,u,np.sqrt(d)); r=np.where(g,y-T*(B@c),0); return d,(N@(A*w[:,None]).T)[0],r
def fitset(t,F,E,M,o,U,quad=False):
    out=[fit(t,F[k],E[k],M[k],o,U[k],quad) for k in range(len(F))]; return tuple(np.array([q[i] for q in out]) for i in range(3))
def blocks(n,L,B,rng):
    k=int(np.ceil(n/L)); st=rng.integers(0,n-L+1,size=(B,k)); return (st[:,:,None]+np.arange(L)).reshape(B,-1)[:,:n]
def boot(sa,sb,idx):
    ra=sa[2]-sa[2].mean(1,keepdims=True); rb=sb[2]-sb[2].mean(1,keepdims=True); out=np.empty((len(idx),len(sa[0])))
    for i,j in enumerate(idx): out[i]=(np.einsum("kt,kt->k",sa[1],ra[:,j])-np.einsum("kt,kt->k",sb[1],rb[:,j]))*1e6
    return out
def stats(x,w,groups):
    W=[w/w.sum()]; xm=(w*x).sum()/w.sum(); W.append(w*(x-xm)/(w*(x-xm)**2).sum())
    for g in groups: q=np.where(g,w,0); W.append(q/q.sum())
    return np.array(W)
