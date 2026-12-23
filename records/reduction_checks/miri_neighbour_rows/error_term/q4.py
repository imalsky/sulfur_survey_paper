"""Robustness of the added term; bin-to-bin correlation; shared component; split scan; real transit vs fake factor under drift time scales; spread of the claim's statistic; real-spectrum second differences."""
from core import *; from q2 import rot,shapes,KER; from q3 import modes,fit,nll
rng=np.random.default_rng(11)
def add(o,z): 
    w0=setup(o,o.q0,[o.r1],tr=False)[0][0]; e0=o.sw*np.linalg.norm(w0)*1e6; a=np.linspace(0,400,801); L=np.array([-.5*np.sum(np.log(1+(x/e0)**2)[None]+z**2/(1+(x/e0)**2)[None]) for x in a]); P=np.exp(L-L.max());P/=P.sum(); c=np.cumsum(P); return a[L.argmax()],a[np.searchsorted(c,.16)],a[np.searchsorted(c,.84)],e0
SC={}
for v in VIS:
    o=load(v); z,s2,lev=modes(o); M=len(z); print('=====',v); base=add(o,z); D0=np.load(v+'.npz')['D0']*1e6
    s='  added ppm: base %.0f (%.0f-%.0f) = %.2f%% of depth'%(*base[:3],base[0]/D0*100)
    for lab,kw in (('slope also removed',dict(deg=1)),('quadratic baseline',dict(quad=True)),('modes cut .03',dict(cut=.03)),('modes cut .3',dict(cut=.3)),('dips before only',dict(sel=o.fin<0)),('dips after only',dict(sel=o.fin>0))):
        zz=modes(o,**kw)[0]; s+=' | %s %.0f (%d)'%(lab,add(o,zz)[0],len(zz))
    o6=load(v,120); s+=' | 120 slots %.0f'%add(o6,modes(o6)[0])[0]; print(s)
    # correlation between bins, standardised by the additive model
    f=np.sqrt(1+(base[0]/base[3])**2); u=z/f; c1=np.mean(u[:,1:]*u[:,:-1])/np.mean(u**2); c2=np.mean(u[:,2:]*u[:,:-2])/np.mean(u**2)
    # reference: independent bins, same mean removal
    W=1/o.sw; qx=(W/np.linalg.norm(W)); R=rng.standard_normal((4000,M,20))*f; R=(R-(R@qx)[...,None]*qx)/np.sqrt(lev)/f; r1=(R[...,1:]*R[...,:-1]).mean((1,2))/(R**2).mean((1,2)); r2=(R[...,2:]*R[...,:-2]).mean((1,2))/(R**2).mean((1,2))
    ev=lambda x:np.linalg.svd(x,compute_uv=False)[...,0]**2/(x**2).sum((-1,-2)); e1=ev(R)
    print('  bin correlation lag1 %+.2f (independent %+.2f +- %.2f), lag2 %+.2f (%+.2f +- %.2f); leading component share %.2f (independent %.2f, 95pc %.2f)'%(c1,r1.mean(),r1.std(),c2,r2.mean(),r2.std(),ev(u),e1.mean(),np.percentile(e1,95)))
    # shared: weighted mean and slope over bins per mode vs independent-bin prediction, white + additive term
    zr=modes(o,deg=-1)[0]; y=zr*o.sw; X=np.stack([np.ones(20),xb],1); Wm=np.diag(1/o.sw**2); G=np.linalg.inv(X.T@Wm@X)@X.T@Wm; b=y@G.T; V=G@np.diag((o.sw*f)**2)@G.T; q=b/np.sqrt(np.diag(V)); n0=base[3][0]/o.sw[0]
    print('  shared: mean over bins %.1f x, slope over wavelength %.2f x what independent bins give (rms over %d modes); at real transit slope excess %.0f ppm/um'%(*np.sqrt((q**2).mean(0)),M,np.sqrt(max(0,(q[:,1]**2).mean()-1)*V[1,1])*n0))
    # split scan, factor model
    sc=[fit(z,np.stack([xb<k,xb>k],1)*1.)[1] for k in np.arange(-1.75,1.76,.25)]; SC[v]=-np.array(sc)
    # drift time scale: calibrate c so mean mode power matches, then scatter at real transit from full code (ramp rate free)
    U,Z,_=rot(o); Q=o.Q; B=U.T@Q/np.linalg.norm(Q-Q.mean(0),axis=0); uu,ss,_=np.linalg.svd(B,full_matrices=False); uu=uu[:,ss**2>.1*ss[0]**2]; S0=setup(o,o.q0,tr=False); idx=[int(np.argmin(abs(o.fin-k))) for k in KF if np.min(abs(o.fin-k))<.01]; SF=[setup(o,Q[:,i]) for i in idx]; NS=300
    c_=base[0]/(base[3][0]/o.sw[0])  # slot-white-equivalent of the extra, ppm->flux
    out=[]
    for tau in (.1,.4,1.6,6.4):
        K=KER(o.t,tau); K=K/np.mean(np.diag(uu.T@U.T@K@U@uu)); L=np.linalg.cholesky(K+1e-9*np.eye(len(K))); Y=rng.standard_normal((len(o.t),NS*20))*np.tile(o.sw,NS)+(L@rng.standard_normal((len(o.t),NS*20)))*c_; sw=np.tile(o.sw,NS)
        d,e=amp(o,S0,Y,sw); r=d.reshape(NS,20); ex=np.sqrt(np.maximum(0,r.var(0)-(e.reshape(NS,20)**2).mean(0))); fr=np.sqrt(np.mean((d/e)**2)); ds,es=map(np.array,zip(*[amp(o,S,Y,sw) for S in SF])); zz=z_of(ds.reshape(len(idx),NS,20),es.reshape(len(idx),NS,20),1); md=np.median(fac(zz,1),0); rm=np.sqrt((fac(zz,1)**2).mean(0))
        bl=np.sqrt((zz[...,:10]**2).sum(-1).mean(0)/9); rd=np.sqrt((zz[...,10:]**2).sum(-1).mean(0)/9)
        out.append('tau %.1f h: real %.2f, claim median-stat %.2f +- %.2f, <7.5 %.2f+-%.2f >7.5 %.2f+-%.2f, added at real %.0f ppm'%(tau,fr,md.mean(),md.std(),bl.mean(),bl.std(),rd.mean(),rd.std(),np.sqrt(np.mean(ex**2))))
    print('  '+'\n  '.join(out))
    # real spectrum: second differences over white error
    d,e=amp(o,S0,o.Y,o.sw); dd=d[2:]-2*d[1:-1]+d[:-2]; vv=e[2:]**2+4*e[1:-1]**2+e[:-2]**2; va=6*base[0]**2; print('  real spectrum 2nd differences: rms/white %.2f, <7.5 %.2f, >7.5 %.2f; with the added term %.2f'%(np.sqrt(np.mean(dd**2/vv)),np.sqrt(np.mean((dd**2/vv)[:9])),np.sqrt(np.mean((dd**2/vv)[9:])),np.sqrt(np.mean(dd**2/(vv+va)))))
print('split scan (edge um 5.75..9.25): lnL of 2-band factor relative to its best, by visit'); 
for v in VIS: print('  %-10s'%v,(SC[v]-SC[v].max()).round(1))
t=sum(SC.values()); print('  sum       ',(t-t.max()).round(1),'edges',np.arange(-1.75,1.76,.25)+7.5)
