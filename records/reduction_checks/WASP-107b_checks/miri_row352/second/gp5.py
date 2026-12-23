import sys; sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check')
from r107 import *
from multiprocessing import Pool
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
import pickle,time
D_='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check/'
NB=240
TA=np.array([.05,.1,.2,.4,.8,1.6])   # hours, OU time
def prep(v,y,ld,dts):
    """clip, normalise, bin in time; returns time, y, white sigma of a binned point, T, D, {dt: Dfake}"""
    tt=v.tm[v.use];y=y[v.use];ok=clip(y);tt=tt[ok];y=y[ok];y=y/np.median(y[-(len(y)//5):])
    T,D=shape(v,tt,ld);F=[]
    for dt in dts: T2,D2=shape(v,tt,ld,dt/24.);F.append(T*D2/T2*1.)
    A=np.stack([T,T*(tt-tt.mean()),D],1)
    r=np.diff(y)/np.sqrt(2);sw=1.4826*np.median(abs(r-np.median(r)))        # point-to-point noise: free of drift
    ix=np.array_split(np.arange(len(tt)),NB);n=np.array([len(i) for i in ix]);m=lambda a:np.array([a[i].mean() for i in ix])
    y0=y-0.;return m(tt),m(y0),sw/np.sqrt(n.mean()),m(T),m(D),[m(f) for f in F]
def basis(tt,T,D,ramp,extra=None):
    x=tt-tt.mean();tau=tt-tt[0];B=[]
    for r in (R1 if ramp else [None]):
        B.append(np.stack([T,T*x]+([T*np.exp(-r*tau)] if ramp else [])+[D]+([] if extra is None else [extra]),1))
    return np.array(B)        # nr,n,k
def solve(B,Y,s,ramp,ip=(3,)):
    """Y (m,n). flat prior in r1 in [5,100]. returns mean and sigma for parameter indices ip"""
    N=np.linalg.inv(np.einsum('rni,rnj->rij',B,B));c=np.einsum('rij,rnj,mn->rmi',N,B,Y);res=Y[None]-np.einsum('rni,rmi->rmn',B,c);chi=(res**2).sum(2)/s**2
    L=-.5*(chi-chi.min(0));L=L+(np.log(R1)[:,None] if ramp else 0);P=np.exp(L-L.max(0));P/=P.sum(0);out=[]
    for i in ip: m=(P*c[:,:,i]).sum(0);out.append((m,np.sqrt((P*(N[:,i,i][:,None]*s**2+(c[:,:,i]-m)**2)).sum(0))))
    b=chi.argmin(0);return out,np.array([res[b[j],j] for j in range(len(Y))]),b
def reml(tt,y,A,s):
    """profile restricted likelihood for red amplitude (units of s) and white scale on a tau grid"""
    dT=abs(tt[:,None]-tt[None])*24;out=[];n=len(y)
    for tau in TA:
        K=np.exp(-dT/tau)
        def nl(p):
            C=s**2*(np.exp(2*p[0])*K+np.exp(2*p[1])*np.eye(n));L=cho_factor(C,lower=True);W=cho_solve(L,A);M=A.T@W;b=np.linalg.solve(M,W.T@y);r=y-A@b
            return .5*(r@cho_solve(L,r))+np.log(np.diag(L[0])).sum()+.5*np.linalg.slogdet(M)[1]
        q=min((minimize(nl,[p0,0.],method='L-BFGS-B',bounds=[(-5,3),(-.5,.7)]) for p0 in (-.5,-2.)),key=lambda z:z.fun);out.append((q.fun,np.exp(q.x[0]),np.exp(q.x[1])))
    return np.array(out)
def job(a):
    t,i,dts,row=a;v=load(t);rng=np.random.default_rng(1000+i);ld=v.ld[i]
    if row is None: cols=v.rows[i][np.logical_not(v.m4.all(0)[v.rows[i]])]
    else: cols=[row]
    tt,y,s,T,D,F=prep(v,bincurve(v,cols),ld,dts);y=y-0.;Rm=v.ramp;ip=3 if Rm else 2
    B=basis(tt,T,D,Rm);(o,),res,b=solve(B,y[None],s,Rm,(ip,));e0=o[1][0]
    fk=[]
    for f in F:
        Bf=basis(tt,T,D,Rm,f);(q,),_,_=solve(Bf,y[None],s,Rm,(ip+1,));fk.append((q[0][0]*1e6,q[1][0]*1e6))
    A=B[b[0]];g=reml(tt,res[0],A,s)
    return dict(t=t,i=i,w=v.w[cols].mean(),d=(v.o['rp']**2+o[0][0])*1e6,e=e0*1e6,s=s*1e6,rmsb=res[0].std()/s,fk=np.array(fk),g=g,tt=tt,T=T,D=D,F=F,b=int(b[0]),A=A)
def sim(q,tau,a,wh,ramp,nsim=300,seed=0):
    rng=np.random.default_rng(seed);tt=q['tt'];n=len(tt);K=np.exp(-abs(tt[:,None]-tt[None])*24/tau);C=np.linalg.cholesky(a**2*K+wh**2*np.eye(n)+1e-10*np.eye(n));Y=(q['s']*1e-6)*(rng.standard_normal((nsim,n))@C.T)
    if ramp: Y=Y+q['T']*0
    return Y
