"""Coordinator's three claims, HD209458b; and a replica of the real measurement slid through the stretch before first contact."""
from gplib import *; import batman
np.set_printoptions(linewidth=200,suppress=True)
v='HD209458b'; o=Visit(v); o.rhs(); t=o.t; n=len(t); pos=o.pos
q=o.fit(None,full=True)[2]; md=np.array([RHO[np.searchsorted(np.cumsum(q.sum(1)[:,i]),.5)]/60 for i in range(20)]); print('median length, minutes, per bin',md.round(1))
rat=lambda D,E:np.median(ratio(D,E))
g=[o.fit(j) for j in pos]; w=[o.fit(j,white=True) for j in pos]; d,e=(np.array([x[i] for x in g]) for i in (0,1)); dw,ew=(np.array([x[i] for x in w]) for i in (0,1))
q0=o.X0[:,0]; h=o.tn/3600; k=np.arange(n); C=np.stack([np.cos(np.pi*m*(k+.5)/n) for m in range(1,n)],1); C/=np.sqrt((C**2).sum(0)); A=o.X[:,:3]; Rs=resid(A,o.Y); c=C.T@Rs; per=2*(t[-1]+t[1])/np.arange(1,n)
cw=(C.T@resid(A,np.random.default_rng(0).standard_normal((n,1000)))); cal=(cw**2).mean(1)
def excess(sel,gr): return np.sqrt((c[sel][:,gr]**2).mean()/cal[sel].mean())
bd=[(5000,1e6),(1500,5000),(800,1500),(450,800),(330,450),(220,330),(120,220),(40,120)]; G=[slice(5*i,5*i+5) for i in range(4)]
def whiten(lo,hi):
    cc=c.copy()
    for a,b in bd:
        if a>=lo and b<=hi:
            s_=(per>=a)&(per<b)
            for g_ in G: cc[np.ix_(s_,np.arange(20)[g_])]/=max(excess(s_,g_),1.)
    return o.Y+C@(cc-c)
def show(tag,Y):
    o.rhs(Y); D=np.array([o.fit(j) for j in pos]); W=np.array([o.fit(j,white=True) for j in pos]); r,w=o.fit(None),o.fit(None,white=True); r0=r[1]/w[1]; print('  %-46s white ratio %.2f GP ratio %.2f | real err GP/white %.2f (blue %.2f red %.2f) | fake-dip err GP/white %.2f'%(tag,np.median(ratio(W[:,0],W[:,1])),np.median(ratio(D[:,0],D[:,1])),np.median(r0),np.median(r0[:10]),np.median(r0[10:]),np.median(D[:,1]/W[:,1])),flush=True)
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

B=[(5000,1e6),(1500,5000),(800,1500),(450,800),(330,450),(220,330),(120,220),(40,120)]
def psd(Yx,tx,ramp):
    X=np.stack([np.ones(len(tx)),tx]+([np.exp(-r*tx/24) for r in (20,60,150)] if ramp else []),1); R=resid(X,Yx)/sptp(Yx); m=len(tx); wn=resid(X,np.random.default_rng(1).standard_normal((m,60))); F=lambda R:abs(np.fft.rfft(R,axis=0)[1:])**2; T=1/np.fft.rfftfreq(m,1.27243)[1:]; p,pc=F(R),F(wn)
    return np.array([[p[(T>=a)&(T<b)][:,g_].mean()/pc[(T>=a)&(T<b)].mean() for a,b in B] for g_ in (slice(0,10),slice(10,20))])
s0=np.searchsorted(ti,0.); N0=len(ti)-s0; print('power over point-to-point noise, periods',B)
for nm,a,b,rp in (('discarded stretch, first 1.1 h dropped, line',s0-6800,s0,False),('discarded stretch, all, with ramp',0,s0,True),('fitted stretch before contact, line',s0,len(ti),False)): print('  %-46s blue %s red %s ; point-to-point ppm %.0f'%((nm,)+tuple(x.round(1) for x in psd(Y[max(a,0):b],ti[max(a,0):b]-ti[max(a,0)],rp))+(np.median(sptp(Y[max(a,0):b]))*1e6,)))
i=np.linspace(0,len(ti)-nn,19).astype(int); print('19 replicas, starts h',((ti[i]-ti[0])).round(2))
for ramp in (False,True):
    for one in (False,True):
        r=[rep(j,Y,ramp,one) for j in i]; f=lambda q:np.array([ratio(*x[q]) for x in r]); late=ti[i]-ti[0]>1.3; print('  ramp',ramp,'one length' if one else 'per bin   ','white: all %.2f, start>1.3 h %.2f | GP: all %.2f, start>1.3 h %.2f, range %.2f-%.2f | GP abs rms/err start>1.3 h %.2f'%(np.median(f(0)),np.median(f(0)[late]),np.median(f(1)),np.median(f(1)[late]),f(1).min(),f(1).max(),np.median(np.array([np.sqrt(((x[1][0]/x[1][1])**2).mean()) for x in r])[late])),flush=True)
