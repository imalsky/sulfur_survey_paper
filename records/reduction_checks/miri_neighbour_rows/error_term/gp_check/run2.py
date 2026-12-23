from my import *
mode=sys.argv[2]
X0=lambda i:np.stack([Q[:,i],q0,np.ones(n),x]+([np.exp(-50/24*h)] if ramp else []),1)
rng=np.random.default_rng(abs(hash(mode))%1000 if 0 else sum(map(ord,mode))); base=[0,1,2]; NS=100
ds=lambda a,r,m:celerite2.GaussianProcess(terms.Matern32Term(sigma=a,rho=r),t=h,yerr=1.).dot_tril(rng.standard_normal((n,m)))
KS=('gp.py','pub','wide')
R=rhs(Y); F={i:fit(R,3+1+i,base) for i in pos}; F0=fit(R,0,[1,2]); w=np.array([wm(F[i]) for i in pos]); obsW=np.median(scat(w[:,0]*sg,w[:,1]*sg)); w0=wm(F0)
def go(S,Ws):
    m=S.shape[1]//20; R=rhs(S); SG=np.tile(sg,m); D={k:[] for k in range(len(Ws)+1)}
    for tg,b in [(0,[1,2])]+[(4+i,base) for i in pos]:
        o=fit(R,tg,b)
        for k in D: a=wm(o) if k==0 else marg(o,np.tile(Ws[k-1],(1,1,m)))[:2]; D[k].append([(q*SG).reshape(m,20) for q in a])
    out=[]
    for k in D: d,e=np.array(D[k]).transpose(1,0,2,3); out.append((np.median(scat(d[1:],e[1:]),0),np.sqrt(np.mean((d[0]/e[0])**2))))
    return out
WS=[prior(k,sg) for k in KS]; obs={}
for nm,w_ in zip(KS,WS):
    g=np.array([marg(F[i],w_)[:2] for i in pos]); f=scat(g[:,0]*sg,g[:,1]*sg); obs[nm]=np.median(f); g0=marg(F0,w_); sh=(g0[0]-w0[0])*sg*1e6; pa=g0[2].sum((0,2)); c=np.cumsum(pa,0)
    if nm=='pub': P=g0[2]
    if mode=='own':
        hi=np.array([AMP[np.searchsorted(c[:,b],.975)]*sg[b]*1e6 for b in range(20)]); r=g0[1]/w0[1]
        print('DATA',v,nm,'median %.2f (no GP %.2f) per pos %s | real err ratio median %.2f blue %.2f red %.2f range %.2f-%.2f | shift rms %.0f mean %+.0f max %.0f ppm, max/white err %.2f, >1 white err %d | amp 97.5pc max bin %.0f ppm; max mass in top grid step inside prior %.3f'%(obs[nm],obsW,f.round(2),np.median(r),np.median(r[:10]),np.median(r[10:]),r.min(),r.max(),sh.std(),sh.mean(),abs(sh).max(),(abs(sh)/(w0[1]*sg*1e6)).max(),(abs(sh)>w0[1]*sg*1e6).sum(),hi.max(),max(pa[np.isfinite(w_[0,:,b]),b][-1] for b in range(20))))
def rep(l,o):
    f,r=o[0]; print('  %-18s white fake %.2f+-%.2f (data %.2f), real %.2f |'%(l,f.mean(),f.std(),obsW,r),' | '.join('GP %s fake %.2f+-%.2f, P(>=data %.2f)=%.2f, real rms/quoted %.2f'%(k,g.mean(),g.std(),obs[k],np.mean(g>=obs[k]),q) for k,(g,q) in zip(KS,o[1:])),flush=True)
if mode=='own':
    # posterior predictive from each bin's own GP posterior
    S=np.empty((n,NS*20)); pk=P.sum(2)
    for b in range(20):
        c=rng.choice(pk[...,b].size,NS,p=pk[...,b].ravel()/pk[...,b].sum()); 
        for s,i in enumerate(c): S[:,s*20+b]=ds(AMP[i%len(AMP)],RHO[i//len(AMP)],1)[:,0]
    rep('own fitted GP',go(S,WS)); rep('white',go(rng.standard_normal((n,NS*20)),WS))
else:
  for hr in (float(mode),):
    u=ds(1.,hr,300); ex=[]
    for i in pos: H=np.linalg.pinv(X0(i))[0]; ex.append(np.var(H@u)/(H@H)-1)
    a=np.sqrt((obsW**2-1)/np.median(ex))
    for _ in range(2): q=go(ds(a,hr,20*20),[]); a*=np.sqrt((obsW**2-.9)/max(np.mean(q[0][0])**2-.9,.02))
    rep('%.1f h amp %.3f'%(hr,a),go(ds(a,hr,20*NS),WS))
print('%.0f s'%(time.time()-T0))
