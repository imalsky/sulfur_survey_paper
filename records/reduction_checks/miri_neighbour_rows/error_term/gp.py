"""Does a Gaussian process on each light curve bring the scatter of fake dips down to their quoted errors? gp.py VISIT
Native cadence (HD 209458b binned by 4). Model: fake dip, real transit, line, ramp (rate marginalised), white noise, and a kernel whose
amplitude and length are marginalised on a grid: length log-uniform 29 s to 1 d (the prior of the published WASP-80b fit), amplitude
log-uniform, 0.003 to 1 of the noise of one sample: not the published range, which gp_check/my.py uses. Linear terms and the noise scale are integrated analytically. The same code runs on simulated light curves with known noise."""
import sys, time
from core import *
import celerite2
from celerite2 import terms
v=sys.argv[1]; T0=time.time(); z=np.load(D+v+'.npz'); t,Y,q0,Q=z['t'],z['Y'],z['q0'],z['Q']
if v=='HD209458b':
    m=len(t)//4*4; f=lambda a:a[:m].reshape((m//4,4)+a.shape[1:]).mean(1); t,Y,q0,Q=f(t),f(Y),f(q0),f(Q)
n=len(t); fin=z['fin']; pos=[int(np.argmin(abs(fin-k))) for k in KF if np.min(abs(fin-k))<.01]; K=len(pos); ramp=bool(z['ramp'])
R=R1 if ramp else R1[:1]*0; sw=1.4826*np.median(abs(np.diff(Y,axis=0)),0)/2**.5; Y=Y/sw
RHO=np.geomspace(29/86400,1,13); AMP=np.geomspace(.003,1,14)     # length in days; amplitude over the white noise of one sample
X=np.concatenate([q0[:,None],np.ones((n,1)),(t-t.mean())[:,None],Q[:,pos]]+([np.exp(-np.outer(t-t[0],R))] if ramp else []),1); sc=np.sqrt((X**2).mean(0)); X=X/sc
rng=np.random.default_rng(11); NS=10
def kern(k,a,r): return terms.Matern32Term(sigma=a,rho=r) if k=='mat' else terms.RealTerm(a=a*a,c=1/r)
def draw(a,rh,m):
    g=celerite2.GaussianProcess(terms.Matern32Term(sigma=a,rho=rh),t=t,yerr=1.); return g.dot_tril(rng.standard_normal((n,m)))
SIM={'white':rng.standard_normal((n,20*NS))}
E0=None; wl=lambda A,i:np.linalg.inv(A.T@A)[i,i]**.5
A=np.stack([q0,np.ones(n),t-t.mean()]+([np.exp(-R[7]*(t-t[0]))] if ramp else []),1); h=np.linalg.pinv(A)[0]; e1=np.sqrt(h@h)
for lab,hr in (('5 min',5/60),('0.5 h',.5),('2 h',2.)):
    u=draw(1.,hr/24,400)-0; base=rng.standard_normal((n,400)); drift=(h@(u)); # variance of drift+white at unit amplitude, minus white
    ex=np.var(drift)-e1**2; amp_=np.sqrt(e1**2*(1.6**2-1)/max(ex,1e-12)); SIM[lab]=draw(min(amp_,3.),hr/24,20*NS)
ALL=np.concatenate([Y]+list(SIM.values()),1); lab=['data']+list(SIM); sl={'data':slice(0,20)}; k0=20
for s in SIM: sl[s]=slice(k0,k0+20*NS); k0+=20*NS
def gram(gp):
    KX=gp.apply_inverse(X); KY=gp.apply_inverse(ALL); return X.T@KX,KX.T@ALL,(ALL*KY).sum(0),gp._log_det if hasattr(gp,'_log_det') else np.sum(np.log(gp._d))
def solve(G,cols,i0=0):
    """amplitude, variance per noise unit, lnL of each column of ALL for the design columns; the first is the target"""
    g,b,yy,ld=G; c=np.array(cols); N=np.linalg.inv(g[np.ix_(c,c)]); w=N@b[c]; rss=yy-(b[c]*w).sum(0); nu=n-len(c)
    return w[0]/sc[c[0]],N[0,0]/sc[c[0]]**2*rss/nu,-.5*nu*np.log(rss)-.5*ld-.5*np.linalg.slogdet(g[np.ix_(c,c)])[1]
def scan(Gs):
    """target amplitude on the (kernel, ramp) grid for the real transit and each fake dip"""
    out=[]
    for j in [None]+list(range(K)):
        base=[0,1,2] if j is None else [3+j,0,1,2]; r=[[solve(G,base+([3+K+q] if ramp else [])) for q in range(len(R))] for G in Gs]
        out.append([np.array([[x[i] for x in y] for y in r]) for i in range(3)])
    return out
def mix(a,vv,L):
    P=np.exp(L-L.max((0,1))); P/=P.sum((0,1)); m=(P*a).sum((0,1)); return m,np.sqrt((P*(vv+a**2)).sum((0,1))-m**2),P
g0=[gram(celerite2.GaussianProcess(terms.Matern32Term(sigma=1e-6,rho=.01),t=t,yerr=1.))]; res={'white only':scan(g0)}
lr=np.log(R)[None,:,None] if ramp else 0.
for k in ('mat','exp'):
    res[k]=scan([gram(celerite2.GaussianProcess(kern(k,a,r),t=t,yerr=1.)) for r in RHO for a in AMP]); print(v,k,'%.0f s'%(time.time()-T0),flush=True)
SW=np.concatenate([sw]+[np.tile(sw,NS)]*len(SIM))*1e6; save={}
for nm,o in res.items():
    for shared in ((False,True) if nm=='exp' else (False,)):
        d=[];e=[]
        for a,vv,L in o:
            L=L+lr
            if shared:   # one length for all 20 bins, as in the K2-18b fit: weight each length by its likelihood over the bins
                q=np.log(np.exp(L.reshape(len(RHO),len(AMP),L.shape[1],-1)-L.max((0,1))).sum((1,2))); S=q.reshape(len(RHO),-1,20).sum(2); S=np.repeat(S,20,1)-q; L=L+np.repeat(S,len(AMP),0)[:,None]
            m,s,P=mix(a,vv,L); d.append(m*SW); e.append(s*SW)
            if a is o[0][0]: P0=P
        d,e=np.array(d),np.array(e); tag=nm+(' shared length' if shared else ''); print('=====',v,tag,'| positions',K)
        for s in lab:
            dd=d[1:,sl[s]].reshape(K,-1,20); ee=e[1:,sl[s]].reshape(K,-1,20); f=fac(z_of(dd,ee,0),0); zz=z_of(dd,ee,0); b=lambda i:np.sqrt((zz[...,i]**2).mean()*20/19); md=np.median(f,0)
            print('  %-6s fake-dip scatter / error: median %.2f%s rms %.2f | <7.5 %.2f >7.5 %.2f | fake err %.0f ppm'%(s,md.mean(),'' if s=='data' else ' +- %.2f'%md.std(),np.sqrt((f**2).mean()),b(blue),b(red),np.median(ee)),end='')
            r0,re=d[0,sl[s]],e[0,sl[s]]
            if s=='data': print(' | real err ppm',np.round(np.median(re)),'<7.5',np.round(np.median(re[blue])),'>7.5',np.round(np.median(re[red])))
            else: print(' | real transit: rms(depth error)/quoted %.2f, quoted %.0f'%(np.sqrt(np.mean((r0/re)**2)),np.median(re)))
        if nm!='white only':
            q=P0.reshape(len(RHO),len(AMP),P0.shape[1],-1)[...,:20].sum(2); print('  length, h, per bin (posterior median)',np.array([RHO[np.searchsorted(np.cumsum(q[...,i].sum(1)),.5)]*24 for i in range(20)]).round(2),'\n  amplitude ppm',np.array([AMP[np.searchsorted(np.cumsum(q[...,i].sum(0)),.5)]*sw[i]*1e6 for i in range(20)]).round(0))
        save[tag+' d']=d[:,:20]; save[tag+' e']=e[:,:20]
w=save['white only d'][0]
for k_ in ('mat','exp','exp shared length'):
    x,y=save[k_+' d'][0],save[k_+' e'][0]; print(v,k_,'real transit: error ratio to white fit',np.round(np.median(y/save['white only e'][0]),2),'per bin',(y/save['white only e'][0]).round(2),'| depth change minus mean rms %.0f ppm, mean %+.0f'%((x-w).std(),(x-w).mean()))
np.savez(D+'gp_'+v+'.npz',**save); print('%.0f s'%(time.time()-T0))
