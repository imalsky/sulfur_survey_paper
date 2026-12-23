"""Independent grid GP: own algebra. my.py VISIT"""
import numpy as np, celerite2, sys, time
from celerite2 import terms
v=sys.argv[1]; T0=time.time(); z=np.load('/scratch/imalsky/miri_err_review/'+v+'.npz')
t,Y,q0,Q,fin=[z[k] for k in ('t','Y','q0','Q','fin')]; ramp=bool(z['ramp'])
if v=='HD209458b':
    m=len(t)//4*4; f=lambda a:a[:m].reshape((m//4,4)+a.shape[1:]).mean(1); t,Y,q0,Q=map(f,(t,Y,q0,Q))
n=len(t); h=(t-t[0])*24; sg=np.std(np.diff(Y,axis=0),axis=0)/2**.5; Y=(Y-Y.mean(0))/sg
RHO=np.geomspace(29/3600,24,13); AMP=np.geomspace(.001,25,25); RT=np.linspace(5,100,20)/24 if ramp else np.array([0.])
x=(h-h.mean())/np.ptp(h); B={'q0':q0,'one':np.ones(n),'x':x,'x2':x*x-np.mean(x*x)}
names=list(B); X=np.stack(list(B.values())+[Q[:,i] for i in range(Q.shape[1])]+([np.exp(-r*h) for r in RT] if ramp else []),1); nq=4; nr=nq+Q.shape[1]
KF=(-1.3,-1,-.7,-.4,.4,.7,1,1.3); pos=[int(np.argmin(abs(fin-k))) for k in KF if np.min(abs(fin-k))<.01]
GP=[celerite2.GaussianProcess(terms.Matern32Term(sigma=a,rho=r),t=h,yerr=1.) for r in RHO for a in AMP]; XX=[];LD=[]
for g in GP: KX=g.apply_inverse(X); XX.append((X.T@KX,KX)); LD.append(np.log(g._d).sum())
def rhs(D): return [(kx.T@D,(D*g.apply_inverse(D)).sum(0)) for g,(_,kx) in zip(GP,XX)]
def fit(R,target,base):
    out=[]
    for (G,_),(b,yy),ld in zip(XX,R,LD):
        for q in range(len(RT)):
            c=[target]+base+([nr+q] if ramp else []); C=np.linalg.cholesky(G[np.ix_(c,c)]); Ci=np.linalg.inv(C); u=Ci@b[c]; rss=yy-(u*u).sum(0); nu=n-len(c)
            est=Ci[:,0]@u; var=(Ci[:,0]**2).sum()*rss/nu
            out.append((est,var,-nu/2*np.log(rss/nu)-ld/2-np.log(np.diag(C)).sum()))
    o=np.array(out); return [o[:,i].reshape(len(RHO),len(AMP),len(RT),-1) for i in range(3)]
def prior(kind,sgc):
    la=np.log(AMP)[:,None]+np.log(sgc)[None]; W=np.zeros((len(RHO),len(AMP),len(sgc))); da=np.log(AMP[1]/AMP[0])
    if kind=='gp.py': W[:,(AMP<.0025)|(AMP>1.2)]=-np.inf
    if kind=='pub': W=np.where((la[None]<-11-da/2)|(la[None]>-4+da/2),-np.inf,W)   # ln variance U(-22,-8), Eureka GPModel
    if kind=='rho>5min': W[RHO<5/60]=-np.inf
    if kind=='rho>.5h': W[RHO<.5]=-np.inf
    if kind=='rho<2h': W[RHO>2]=-np.inf
    return W
def marg(o,W):
    a,vv,L=o; L=L+W[:,:,None]; P=np.exp(L-L.max((0,1,2))); P/=P.sum((0,1,2)); m=(P*a).sum((0,1,2)); return m,np.sqrt((P*(vv+(a-m)**2)).sum((0,1,2))),P
def wm(o):
    a,vv,L=[q[0,0] for q in o]; P=np.exp(L-L.max(0)); P/=P.sum(0); m=(P*a).sum(0); return m,np.sqrt((P*(vv+(a-m)**2)).sum(0))
def scat(d,e):
    w=1/e**2; m=(w*d).sum(-1,keepdims=True)/w.sum(-1,keepdims=True); return np.sqrt((w*(d-m)**2).sum(-1)/19)
