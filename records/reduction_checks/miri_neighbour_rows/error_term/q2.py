"""Noise model by restricted likelihood on the whole light curve (real transit, line, ramp + rate derivative projected out), per visit. Red part: OU, one tau.
Gives factor at the REAL transit, at the fakes, and simulated spread of the fake statistic with all overlaps."""
from core import *; import sys, pickle
from scipy.optimize import minimize
TAU=np.array([.05,.1,.2,.4,.8,1.6,3.2,6.4]); lam=xb+7.5; rng=np.random.default_rng(5)
def rot(o,deg=0,quad=False):
    """residual-space rotation, common (deg) part over bins removed; returns U, Z=U'Y/s and leverage"""
    A=nuis(o,o.r1,quad=quad)
    if o.ramp: A=np.concatenate([A,((o.t-o.t0)*np.exp(-o.r1/24*(o.t-o.t0)))[:,None]],1)
    A=A/np.sqrt((A**2).mean(0)); q=np.linalg.qr(A,mode='complete')[0]; U=q[:,A.shape[1]:]
    Z=(U.T@o.Y)/o.sw
    if deg>=0:
        X=np.stack([xb**k for k in range(deg+1)],1)/o.sw[:,None]; qx=np.linalg.qr(X)[0]; Z=Z-(Z@qx)@qx.T; lev=1-(qx**2).sum(1)
    else: lev=np.ones(20)
    return U,Z/np.sqrt(lev),lev
KER=lambda t,tau:np.exp(-abs(t[:,None]-t[None])/tau)
def shapes(o):
    s2=(o.sw*1e6)**2; m=np.mean(s2)
    c=m/s2
    return {'none':np.zeros((20,1)),'factor':np.ones((20,1)),'quad ppm':c[:,None],'2band factor':np.stack([blue,red],1)*1.,'2band ppm':np.stack([blue*c,red*c],1),
            'factor+ppm':np.stack([np.ones(20),c],1)}
def fitm(z2,g,X,use,x0=None):
    """red variance/white variance a2_b = X_b.exp(p), white scale h2; -lnL"""
    k=X.shape[1]
    def nl(p):
        a2=X[use]@np.exp(p[:k]); v=np.exp(p[k])+a2[:,None]*g[None]; return .5*np.sum(np.log(v)+z2[use]/v)
    b=min((minimize(nl,np.r_[np.full(k,s),0.],method='L-BFGS-B',bounds=[(-9,5)]*k+[(-.3,.3)]) for s in (-4.,-1.)),key=lambda q:q.fun)
    return b
def ev(p,z2,g,X,use): k=X.shape[1]; a2=X[use]@np.exp(p[:k]); v=np.exp(p[k])+a2[:,None]*g[None]; return .5*np.sum(np.log(v)+z2[use]/v)
if __name__=="__main__":
    out={}
    for v in VIS:
        o=load(v); U,Z,lev=rot(o); print('=====',v)
        w0=setup(o,o.q0,[o.r1],tr=False)[0][0]; idx=[int(np.argmin(abs(o.fin-k))) for k in KF if np.min(abs(o.fin-k))<.01]; wf=[setup(o,o.Q[:,i],[o.r1])[0][0] for i in idx]
        res={}
        for tau in TAU:
            Kt=KER(o.t,tau); g,E=np.linalg.eigh(U.T@Kt@U); z2=(E.T@Z).T**2; res[tau]=(g,z2,Kt)
        S=shapes(o); all_=np.arange(20); base=None; folds=[np.array_split(rng.permutation(20),5) for _ in range(6)]
        for nm,X in S.items():
            r=[(fitm(res[t][1],res[t][0],X,all_),t) for t in TAU]; b,t=min(r,key=lambda q:q[0].fun); base=b.fun if base is None else base
            cv=0
            for fo in folds:
                for h in fo:
                    tr=np.setdiff1d(all_,h); q,tt=min(((fitm(res[t_][1],res[t_][0],X,tr),t_) for t_ in (TAU if nm!='none' else TAU[:1])),key=lambda q:q[0].fun); cv+=ev(q.x,res[tt][1],res[tt][0],X,h)/len(folds)
            Kt=res[t][2]; a2=X@np.exp(b.x[:-1])*(nm!='none'); R=(w0@Kt@w0)/(w0@w0); Rf=[(w@Kt@w)/(w@w) for w in wf]
            Fr=np.sqrt(np.exp(b.x[-1])+a2*R); Ff=np.sqrt(np.exp(b.x[-1])+np.outer(Rf,a2)); rm=lambda x:np.sqrt(np.mean(x**2))
            if nm=='none': cv0=cv
            print('  %-13s dlnL %+6.1f (k=%d) CV %+6.1f tau %.2f h | factor real: all %.2f <7.5 %.2f >7.5 %.2f | at fakes %.2f'%(nm,base-b.fun,X.shape[1]+(nm!='none'),cv0-cv,t,rm(Fr),rm(Fr[blue]),rm(Fr[red]),rm(Ff)),'by pos',np.sqrt((Ff**2).mean(1)).round(2) if nm=='factor' else '')
        # posterior for 'factor' over (a,tau)
        la=np.linspace(-9,5,141); L=np.array([[ -ev(np.array([a,0.]),res[t][1],res[t][0],np.ones((20,1)),all_) for a in la] for t in TAU]); F=np.array([[np.sqrt(1+np.exp(a)*(w0@res[t][2]@w0)/(w0@w0)) for a in la] for t in TAU])
        P=np.exp(L-L.max()).ravel(); P/=P.sum(); i=np.argsort(F.ravel()); c=np.cumsum(P[i]); q=[F.ravel()[i][np.searchsorted(c,x)] for x in (.025,.16,.5,.84,.975)]; print('  posterior of the real-transit factor, one per visit: 2.5/16/50/84/97.5 %%'%(),np.round(q,2),'P(tau)',P.reshape(L.shape).sum(1).round(2))
        out[v]=q
