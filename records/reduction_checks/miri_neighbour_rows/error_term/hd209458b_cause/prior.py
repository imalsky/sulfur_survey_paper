"""How much of the GP's error comes from its prior alone: white noise and the data, with parts of the prior taken out, all visits. Kernel by maximum likelihood = no averaging over the prior."""
import sys; from gplib import *
v=sys.argv[1]; o=Visit(v,65. if v!='HD209458b' else None); rng=np.random.default_rng(4); n=len(o.t); NS=20; Yd=o.Y.copy()
def fit(j,keep=None,ml=False):
    sg=np.tile(o.sg,o.nY//20); tg=0 if j is None else o.nq+j; c0=[tg]+([0] if j is not None else [])+[1,2]; a,s2,L=[],[],[]
    for k in range(len(o.gp)-1):
        G=o.G[k]; b,yy=o.R[k]
        for q in range(len(RT) if o.ramp else 1):
            c=c0+([o.nr+q] if o.ramp else []); M=np.linalg.cholesky(G[np.ix_(c,c)]); Mi=np.linalg.inv(M); u=Mi@b[c]; rss=yy-(u*u).sum(0); nu=n-len(c); a.append(Mi[:,0]@u); s2.append((Mi[:,0]**2).sum()*rss/nu); L.append(-nu/2*np.log(rss)-o.ld[k]/2-np.log(np.diag(M)).sum())
    a,s2,L=(np.array(z).reshape(len(RHO)*len(AMP),-1,o.nY) for z in (a,s2,L)); lv=2*(np.log(np.tile(AMP,len(RHO)))[:,None]+np.log(sg)); L=L+np.where((lv<-22)|(lv>-8),-np.inf,0)[:,None]; r=np.repeat(RHO,len(AMP)); A=np.tile(AMP,len(RHO))
    if keep is not None: L=L+np.where(keep(r,A),0,-np.inf)[:,None,None]
    if ml: i=np.logaddexp.reduce(L,1).argmax(0); L=np.where((np.arange(len(L))[:,None]==i)[:,None],L,-np.inf)
    p=np.exp(L-L.max((0,1))); p/=p.sum((0,1)); m=(p*a).sum((0,1)); return m*sg/o.sc[tg]*1e6,np.sqrt((p*(s2+(a-m)**2)).sum((0,1)))*sg/o.sc[tg]*1e6
D14=float(o.b['dur'])*86400
V={'as fitted':{},'length under 1000 s':dict(keep=lambda r,A:r<1000),'length over 1000 s':dict(keep=lambda r,A:r>1000),'length under 2 h':dict(keep=lambda r,A:r<7200),'length over 2 h':dict(keep=lambda r,A:r>7200),'maximum-likelihood kernel':dict(ml=True)}
print('=====',v)
for nm,Y in (('white noise',rng.standard_normal((n,20*NS))),('data',Yd)):
    o.rhs(Y); ns=Y.shape[1]//20; w=o.fit(None,white=True)[1]
    for k,a in V.items():
        r=fit(None,**a); F=np.array([fit(j,**a) for j in o.pos]); q=np.median(ratio(F[:,0].reshape(-1,ns,20),F[:,1].reshape(-1,ns,20)),0); x=np.median((r[1]/w).reshape(ns,20),1); print('  %-12s %-28s real err GP/white %.2f, fake-dip ratio %.2f'%(nm,k,np.median(x),np.median(q))+(' | true error/quoted at real transit %.2f'%np.sqrt(((r[0]/r[1])**2).mean()) if ns>1 else ''),flush=True)
