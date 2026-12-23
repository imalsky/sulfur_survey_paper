"""Transit-scale modes only (no kernel): the span of all allowed fake dips (0.1-duration steps), after projecting out real transit, line, ramp and ramp-rate derivative.
Orthonormal modes are the independent 'positions'. Mode amplitude variance in units of white: model shapes compared by likelihood, bins CV, modes CV, visit LOVO."""
from core import *; from q2 import rot,shapes; from scipy.optimize import minimize

rng=np.random.default_rng(7); DEP={}
def modes(o,deg=0,cut=.1,quad=False,sel=None):
    U,Z,lev=rot(o,deg,quad); Q=o.Q if sel is None else o.Q[:,sel]; B=U.T@Q; B=B/np.linalg.norm(o.Q-o.Q.mean(0) if sel is None else Q-Q.mean(0),axis=0); u,s,_=np.linalg.svd(B,full_matrices=False); k=s**2>cut*s[0]**2; return (u[:,k].T@Z),s**2,lev   # modes x bins, z units
def nll(p,z,X): v=1+X@np.exp(p); return .5*np.sum(np.log(v)[None]+z**2/v[None])
def fit(z,X):
    if not X.any(): return np.zeros(X.shape[1])-20,nll(np.zeros(X.shape[1])-20,z,X)
    b=min((minimize(nll,np.full(X.shape[1],s),args=(z,X),method='L-BFGS-B',bounds=[(-9,6)]*X.shape[1]) for s in (-3.,0.)),key=lambda q:q.fun); return b.x,b.fun
if __name__=="__main__":
    A={}
    for v in VIS:
        o=load(v); z,s2,lev=modes(o); M=len(z); ne=s2.sum()**2/(s2**2).sum(); w0=setup(o,o.q0,[o.r1],tr=False)[0][0]; nrm=np.linalg.norm(w0)*1e6; e0=o.sw*nrm; d,ef=amp(o,setup(o,o.q0,tr=False),o.Y,o.sw)
        f2=(z**2).mean(1)*20/19; fb=np.sqrt((z**2).mean(0)); g=lambda x:np.sqrt(np.mean(x**2))
        print('=====',v,'modes kept',M,'participation N_eff %.1f'%ne,'| factor %.2f +- %.2f (modes jackknife) <7.5 %.2f >7.5 %.2f'%(np.sqrt(f2.mean()),np.std(np.sqrt([np.delete(f2,i).mean() for i in range(M)]))*np.sqrt(M-1),g(z[:,blue]),g(z[:,red])),'per mode',np.sqrt(f2).round(2))
        folds=[np.array_split(rng.permutation(20),5) for _ in range(20)]; S=shapes(o); l0=nll(np.array([-20.]),z,np.zeros((20,1)))
        for nm,X in S.items():
            p,l=fit(z,X); cv=np.mean([sum(nll(fit(z[:,np.setdiff1d(np.arange(20),h)],X[np.setdiff1d(np.arange(20),h)])[0],z[:,h],X[h]) for h in fo) for fo in folds]); cm=sum(nll(fit(np.delete(z,i,0),X)[0],z[i:i+1],X) for i in range(M))
            ft=np.sqrt(1+X@np.exp(p)); print('  %-13s dlnL %+6.1f CVbins %+6.1f CVmodes %+6.1f | factor all %.2f <7.5 %.2f >7.5 %.2f'%(nm,l0-l,l0-cv,l0-cm,g(ft),g(ft[blue]),g(ft[red])),end='')
            if nm=='quad ppm':
                a=np.linspace(0,400,801); c2=np.mean((o.sw*1e6)**2); L=np.array([-.5*np.sum(np.log(1+(x/e0)**2)[None]+z**2/(1+(x/e0)**2)[None]) for x in a]); P=np.exp(L-L.max()); P/=P.sum(); q=a[np.searchsorted(np.cumsum(P),[.025,.16,.5,.84,.975])]; print(' | added at the real transit, ppm: best %.0f, 16-84 %.0f-%.0f, 95%% %.0f-%.0f (white err median %.0f, range %.0f-%.0f)'%(a[L.argmax()],q[1],q[3],q[0],q[4],np.median(e0),e0.min(),e0.max()),end=''); A[v]=(z,e0,a[L.argmax()],np.load(v+'.npz')['D0']*1e6)
            print()
    # pooled rules, leave one visit out
    print('\nLOVO: hyperparameter from the other four visits, scored on the left-out visit; lnL gain over no widening')
    def shp(kind,z,e,D,o): 
        return {'common factor':np.ones((20,1)),'common ppm':((50/e)**2)[:,None],'common fraction of depth':((3e-3*D/e)**2)[:,None],'common 2-band factor':np.stack([blue,red],1)*1.}[kind]
    for kind in ('common factor','common ppm','common fraction of depth','common 2-band factor'):
        r=[]
        for v in VIS:
            oth=[u for u in VIS if u!=v]; k=shp(kind,*A[v][:2],A[v][3],0).shape[1]
            fn=lambda p,vs:sum(nll(p,A[u][0],shp(kind,A[u][0],A[u][1],A[u][3],0)) for u in vs); b=minimize(fn,np.full(k,-1.),args=(oth,),method='L-BFGS-B',bounds=[(-9,6)]*k); r.append(nll(np.array([-20.]),A[v][0],np.zeros((20,1)))-fn(b.x,[v]))
        b=minimize(fn,np.full(k,-1.),args=(VIS,),method='L-BFGS-B'); print('  %-26s'%kind,np.round(r,1),'sum %.1f'%sum(r),'in-sample p',np.exp(b.x).round(2),'in-sample gain %.1f'%(sum(nll(np.array([-20.]),A[u][0],np.zeros((20,1))) for u in VIS)-b.fun))
    # shape common, amplitude per visit: exponent gamma, red var ~ e^2 (e/med e)^(-gamma): gamma=0 factor, 2 = constant ppm
    print('common shape: extra var/white var = a_v (e_b/med)^-gamma ; per-visit a_v; lnL gain')
    for gam in (0,1,2,3,4):
        r=[nll(np.array([-20.]),A[u][0],np.zeros((20,1)))-fit(A[u][0],((A[u][1]/np.median(A[u][1]))**-gam)[:,None])[1] for u in VIS]; print('   gamma',gam,np.round(r,1),'sum %.1f'%sum(r))
