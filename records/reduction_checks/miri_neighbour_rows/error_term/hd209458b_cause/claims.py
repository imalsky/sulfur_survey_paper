"""Coordinator's three claims, HD209458b; and a replica of the real measurement slid through the stretch before first contact."""
from gplib import *; import batman
np.set_printoptions(linewidth=200,suppress=True)
v='HD209458b'; o=Visit(v); o.rhs(); t=o.t; n=len(t); pos=o.pos
q=o.fit(None,full=True)[2]; md=np.array([RHO[np.searchsorted(np.cumsum(q.sum(1)[:,i]),.5)]/60 for i in range(20)]); print('median length, minutes, per bin',md.round(1))
rat=lambda D,E:np.median(ratio(D,E))
g=[o.fit(j) for j in pos]; w=[o.fit(j,white=True) for j in pos]; d,e=(np.array([x[i] for x in g]) for i in (0,1)); dw,ew=(np.array([x[i] for x in w]) for i in (0,1))
print('claim 2: GP depth+GP err %.2f | GP depth+white err %.2f | white depth+white err %.2f | white depth+GP err %.2f'%(rat(d,e),rat(d,ew),rat(dw,ew),rat(dw,e)))
k=np.arange(n); C=np.stack([np.cos(np.pi*m*(k+.5)/n) for m in range(1,41)],1); C/=np.sqrt((C**2).sum(0)); A=o.X[:,:3]; Rs=resid(A,o.Y); c=C.T@Rs; f=lambda a,b:np.sqrt((c[a-1:b]**2).mean())
wn=np.random.default_rng(0).standard_normal((n,4000)); cw=C.T@resid(A,wn); fw=lambda a,b:np.sqrt((cw[a-1:b]**2).mean()); print('claim 1: cosine-mode rms (white=1 before the fit), blue / red / all; white noise through the same fit')
for a,b in ((1,2),(3,5),(6,10),(11,20),(21,40)): print('   modes %d-%d: %.2f %.2f %.2f ; white %.2f ; calibrated %.2f'%(a,b,np.sqrt((c[a-1:b,:10]**2).mean()),np.sqrt((c[a-1:b,10:]**2).mean()),f(a,b),fw(a,b),f(a,b)/fw(a,b)))
c2=C.T@(o.Y-o.Y.mean(0)); trend=o.Y-Rs
def score(Y): o.rhs(Y); D=np.array([o.fit(j) for j in pos]); r=rat(D[:,0],D[:,1]); W=np.array([o.fit(j,white=True) for j in pos]); return r,rat(W[:,0],W[:,1])
print('   score as is %.2f (white %.2f)'%score(o.Y))
def swap(p,q):
    cc=c.copy(); a,b=[x-1 for x in p],[x-1 for x in q]; cc[a],cc[b]=c[b],c[a]; return o.Y+C@(cc-c)
for q_ in ((6,7),(7,8),(8,9),(9,10)): print('   modes 1,2 <-> %d,%d: GP %.2f white %.2f'%(q_+score(swap((1,2),q_))))
for p in ((3,4),(4,5),(11,12),(15,16)): print('   modes 1,2 <-> %d,%d: GP %.2f white %.2f'%(p+score(swap((1,2),p))))
rng=np.random.default_rng(5); sc=[]
for _ in range(60):
    pm=rng.permutation(10); cc=c.copy(); cc[:10]=c[pm]; sc.append(score(o.Y+C@(cc-c)))
sc=np.array(sc); print('   60 random orders of modes 1-10: GP median %.2f [16-84%%: %.2f-%.2f], fraction at or under 0.67: %.2f ; white %.2f [%.2f-%.2f]'%(np.median(sc[:,0]),*np.percentile(sc[:,0],[16,84]),(sc[:,0]<=.675).mean(),np.median(sc[:,1]),*np.percentile(sc[:,1],[16,84])))
o.rhs(o.Y)
H=[]
for j in pos: X=o.X[:,[o.nq+j,0,1,2]]; H.append(np.linalg.pinv(X)[0])
H=np.array(H); H/=np.linalg.norm(H,axis=1)[:,None]; K=H@H.T; l=np.linalg.eigvalsh(K); print('claim 3: correlation of the 5 dip filters\n',K.round(2),'\n   independent tests: from the depths %.2f, from their squares %.2f'%(l.sum()**2/(l**2).sum(),25/(K**2).sum()))
q0=o.X0[:,0]; h=o.tn/3600; print('   real transit from %.2f h to the end %.2f h; fake dips cover (h):'%(h[q0>.01*q0.max()][0],h[-1]),[(round(float(o.fin[j]),1),)+tuple(h[o.X0[:,o.nq+j]>.01*o.X0[:,o.nq+j].max()][[0,-1]].round(2)) for j in pos])
# replica: the same 3.6 h geometry (line before, first 0.84 h of a transit at the end), ending before first contact
d=s3(v,('time','optspec','optmask','x','wave_1d')); od=np.argsort(d['x']); ww=d['wave_1d'][od]; xx=d['x'][od]; t0=bins(v)['t'][0]; ti=(d['time']-t0)*24; kk=ti<h[q0>.01*q0.max()][0]-.02; ti=ti[kk]; f=d['optspec'][kk][:,od].astype(float); f=np.where(d['optmask'][kk][:,od]!=0,np.nan,f)
s=1.4826*np.nanmedian(abs(np.diff(f,axis=0)),0)/2**.5; med=np.nanmedian(f,0); m=np.stack([median_filter(np.nan_to_num(f[:,j],nan=med[j]),21) for j in range(f.shape[1])],1); bad=np.logical_or(np.isnan(f),abs(f-m)>5*s); f=np.where(bad,m,f)
Y=np.stack([np.log((lambda y:y/np.median(y))(f[:,(ww>=a)&(ww<a+.25)&(xx!=352)].sum(1))) for a in np.arange(5,10,.25)],1); span=h[-1]; nn=len(h); print('replicas: stretch before first contact %.2f h long'%(ti[-1]-ti[0]))
m4=nn//4*4; b4=lambda a:a[:m4].reshape((m4//4,4)+a.shape[1:]).mean(1); td=b4(o.tn); GPs=[celerite2.GaussianProcess(terms.Matern32Term(sigma=a,rho=r),t=td,yerr=1.) for r in RHO for a in AMP]
def rep(i0,Yx,ramp,one):
    y=b4(Yx[i0:i0+nn]); sg=sptp(Yx[i0:i0+nn])/2; y=(y-y.mean(0))/sg; best=[]
    for rr in (RT if ramp else [0]):
        X=np.stack([b4(q0),np.ones(len(td)),td/td[-1]]+([np.exp(-rr*td/86400)] if ramp else []),1); sc=np.sqrt((X**2).mean(0)); X=X/sc; a,s2,L=[],[],[]
        for G in [None]+GPs:
            KX,KY,ld=(X,y,0.) if G is None else (G.apply_inverse(X),G.apply_inverse(y),np.log(G._d).sum()); M=np.linalg.cholesky(X.T@KX); Mi=np.linalg.inv(M); u=Mi@(KX.T@y); rss=(y*KY).sum(0)-(u*u).sum(0); nu=len(td)-X.shape[1]; a.append(Mi[:,0]@u/sc[0]); s2.append((Mi[:,0]**2).sum()*rss/nu/sc[0]**2); L.append(-nu/2*np.log(rss)-ld/2-np.log(np.diag(M)).sum())
        best.append((a,s2,L))
    B=np.array(best); out=[]
    for wh in (True,False):
        a,s2,L=(B[:,i,:1] if wh else B[:,i,1:] for i in range(3)); L=L.copy()
        if not wh:
            lv=2*(np.log(np.tile(AMP,len(RHO)))[:,None]+np.log(sg)); L=L+np.where((lv<-22)|(lv>-8),-np.inf,0)[None]
            if one: p=np.exp(L-L.max((0,1))).sum(0).reshape(len(RHO),len(AMP),20).sum(1); W=np.exp((lambda z:z-z.max())(np.log(p).sum(1))); L=L+np.repeat(np.log(np.maximum(W[:,None]/p,1e-300)),len(AMP),0)[None]
        p=np.exp(L-L.max((0,1))); p/=p.sum((0,1)); mm=(p*a).sum((0,1)); out.append((mm*sg*1e6,np.sqrt((p*(s2+(a-mm)**2)).sum((0,1)))*sg*1e6))
    return out
i=np.linspace(0,len(ti)-nn,6).astype(int); h0=b4(q0); X=np.stack([q0,np.ones(nn),o.tn/o.tn[-1]],1); fl=np.linalg.pinv(X)[0]; F=np.zeros((6,len(ti)))
for a,j in enumerate(i): F[a,j:j+nn]=fl/np.linalg.norm(fl)
K=F@F.T; print('  six starts (h after exposure start)',(ti[i]-ti[0]).round(2),' filter correlations with next',np.diag(K,1).round(2),' independent tests (squares) %.1f'%(36/(K**2).sum()))
for ramp in (False,True):
    for one in (False,True):
        r=[rep(j,Y,ramp,one) for j in i]; wr=np.array([ratio(*x[0]) for x in r]); gr=np.array([ratio(*x[1]) for x in r]); mg=np.array([(x[1][0]/x[1][1]**2).sum()/(1/x[1][1]**2).sum() for x in r])
        print('  ramp',ramp,'one length' if one else 'per bin   ','white ratio',wr.round(2),'median %.2f'%np.median(wr),'| GP ratio',gr.round(2),'median %.2f'%np.median(gr),'| rms(depth)/err GP',np.array([np.sqrt((( x[1][0]/x[1][1])**2).mean()) for x in r]).round(2),'| mean dip ppm',mg.round(0),'| err GP/white %.2f'%np.median([np.median(x[1][1]/x[0][1]) for x in r]))
