"""Grid-marginalised GP fits of fake dips; linear terms and noise scale analytic. Own code (checked against gp.py's numbers)."""
import numpy as np, celerite2, glob, h5py
from celerite2 import terms
np.set_printoptions(linewidth=210,precision=2,suppress=True)
D='/scratch/imalsky/miri_err_review/'; VIS=['WASP-107b','WASP-80b','WASP-39b','HD209458b','HAT-P-12b']
KF=(-1.3,-1,-.7,-.4,.4,.7,1,1.3); lam=np.arange(20)*.25+5.125
RT=np.linspace(5,100,20)/24
class O: pass
def load(v,nb=None):
    z=np.load(D+v+'.npz'); o=O(); o.v=v; o.t=z['t']; o.Y=z['Y']; o.q0=z['q0']; o.Q=z['Q']; o.fin=z['fin']; o.ramp=bool(z['ramp']); o.dur=float(z['dur'])*24; o.fl=z['fl']; o.l0=z['l0']
    nb=nb or (4 if v=='HD209458b' else 1); o.nb=nb
    if nb>1:
        m=len(o.t)//nb*nb; f=lambda a:a[:m].reshape((m//nb,nb)+a.shape[1:]).mean(1); o.t,o.Y,o.q0,o.Q,o.l0=map(f,(o.t,o.Y,o.q0,o.Q,o.l0))
    o.h=(o.t-o.t[0])*24; o.n=len(o.t); o.sg=np.std(np.diff(o.Y,axis=0),axis=0)/2**.5; o.pos=[int(np.argmin(abs(o.fin-k))) for k in KF if np.min(abs(o.fin-k))<.01]; o.k=o.fin[o.pos]
    return o
WH=[(None,0.)]
def mat(rho=None,amp=None,sho=False):
    rho=np.geomspace(29/3600,24,13) if rho is None else rho; amp=np.geomspace(.001,25,25) if amp is None else amp
    return [((a,r),0.) for r in rho for a in amp]
def two(rs,as_,rl,al): return [((a,r,b,q),0.) for r in rs for a in as_ for q in rl for b in al]
def kern(p):
    k=terms.Matern32Term(sigma=p[0],rho=p[1])
    if len(p)==4: k=k+terms.Matern32Term(sigma=p[2],rho=p[3])
    return k
def run(o,Y,KS,pos=None,extra=None,transit=True,prior=None,poly=1,diag=None,keepP=False):
    """returns d,e [1+npos, ncol]; row 0 = real transit. KS list of (params, lnprior). prior: fn(params, sg col)->ln prior per column"""
    pos=o.pos if pos is None else pos; h=o.h; n=len(h); sg=np.std(np.diff(Y,axis=0),axis=0)/2**.5; y=(Y-Y.mean(0))/sg
    x=(h-h.mean())/np.ptp(h); N=[np.ones(n)]+[x**k for k in range(1,poly+1)]+([] if extra is None else list(extra.T))
    N=np.stack(N,1); s=np.sqrt((N**2).mean(0)); N=N/s; nn=N.shape[1]; R=np.stack([np.exp(-r*h) for r in RT],1) if o.ramp else np.zeros((n,0))
    X=np.concatenate([o.q0[:,None],N,o.Q[:,pos],R],1); ip=1+nn; ir=ip+len(pos); nq=max(R.shape[1],1); var=np.ones(n) if diag is None else diag
    T=[(0,list(range(1,1+nn)))]+[(ip+j,([0] if transit else [])+list(range(1,1+nn))) for j in range(len(pos))]; nc=y.shape[1]
    A=np.zeros((len(T),len(KS)*nq,nc)); VV=A.copy(); L=A.copy()
    for i,(p,lp) in enumerate(KS):
        if p is None: g=celerite2.GaussianProcess(terms.Matern32Term(sigma=1e-7,rho=1.),t=h,diag=var)
        else: g=celerite2.GaussianProcess(kern(p),t=h,diag=var)
        KX=g.apply_inverse(X); G=X.T@KX; b=KX.T@y; yy=(y*g.apply_inverse(y)).sum(0); ld=np.log(g._d).sum(); lpc=lp if prior is None or p is None else lp+prior(p,sg)
        for a,(tg,base) in enumerate(T):
            for q in range(nq):
                c=[tg]+base+([ir+q] if o.ramp else []); C=np.linalg.cholesky(G[np.ix_(c,c)]); Ci=np.linalg.inv(C); u=Ci@b[c]; rss=yy-(u*u).sum(0); nu=n-len(c); m=i*nq+q
                A[a,m]=Ci[:,0]@u; VV[a,m]=(Ci[:,0]**2).sum()*rss/nu; L[a,m]=-nu/2*np.log(rss/nu)-ld/2-np.log(np.diag(C)).sum()+lpc
    P=np.exp(L-L.max(1,keepdims=True)); P/=P.sum(1,keepdims=True); m=(P*A).sum(1); e=np.sqrt((P*(VV+(A-m[:,None])**2)).sum(1)); r=(m*sg*1e6,e*sg*1e6)
    return r+((P.reshape(len(T),len(KS),nq,nc).sum(2),L),) if keepP else r
def zs(d,e):
    w=1/e**2; mu=(w*d).sum(-1,keepdims=True)/w.sum(-1,keepdims=True); return (d-mu)/e
def sc(d,e): z=zs(d,e); return np.sqrt((z**2).sum(-1)/(z.shape[-1]-1))
def pubprior(p,sg):
    """ln variance U(-22,-8)"""
    la=np.log(p[0]*sg); da=np.log(25/.001)/24; w=np.where((la<-11-da/2)|(la>-4+da/2),-np.inf,0.)
    return w
