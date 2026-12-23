"""One general step for all visits. Noise of a bin = white + exchange across its outer row boundaries + smooth part, sizes measured from that visit's own rows (f<8/h);
option: a free Matern per bin on top. Scores over 13 row shifts of the bins, real depths and errors at the production bins, pulls and injection."""
from b3 import *
import sys
v=sys.argv[1]; NS=int(sys.argv[2]); p=prep(v,30); f,F,W,D,w,X,fl,o1=p; o=load(v); k=f<=8; J=np.exp(-abs(np.subtract.outer(w,w))); E=D@D.T; P=lambda la,al:np.exp(2*la)*f[k]**-al
base=nll(f[k],F[k],W,[(E,P(-20,1.))]); fit=lambda fn,x0:minimize(fn,x0,method='Nelder-Mead',options=dict(xatol=.01,fatol=.05,maxiter=300))
pen=lambda x:sum(1e3*max(0,a-1.9)**2+1e3*max(0,.05-a)**2 for a in (x[1],x[3]))
c=fit(lambda x:nll(f[k],F[k],W,[(E,P(x[0],x[1])),(J,P(x[2],x[3]))])+pen(x),[5.,1.2,3.5,.5]); A,al,B,be=np.exp(c.x[0]),np.clip(c.x[1],.05,1.9),np.exp(c.x[2]),np.clip(c.x[3],.05,1.9)
print(v,'rows f<8/h: exchange %.0f ppm h^.5 slope %.2f, common %.0f slope %.2f, lnL gain %.0f'%(A,al,B,be,base-c.fun),flush=True)
z=np.load('rows_'+v+'.npz'); Y=z['Y']; nb=o.nb
if nb>1: m=len(Y)//nb*nb; Y=Y[:m].reshape(m//nb,nb,-1).mean(1)
b0=((w-5)/.25).astype(int); br=np.array([X[b0==0].max()+.5]+[X[b0==i].min()-.5 for i in range(20)])
def mk(s):
    b=np.clip(br+s,X.min()-.5,X.max()+.5); M=np.stack([np.where((X<a)&(X>c),fl,0.) for a,c in zip(b[:-1],b[1:])]); M=M[M.sum(1)>0]; return M/M.sum(1,keepdims=True)
class Tri(tuple): pass
_g=lib.kern
lib.kern=lambda q:(flicker(q[0],q[1])+flicker(q[2],q[3])+terms.Matern32Term(sigma=q[4],rho=q[5])) if isinstance(q,Tri) else _g(q)
Rg=np.geomspace(29/3600,24,7); Ag=np.geomspace(.001,25,13)
def model(kind,M,Ys):
    """Ys list of row arrays -> d,e (positions, nset, nbin)"""
    g=np.sqrt(((M@D)**2).sum(1)); n=len(M); out=[]
    Yb=np.stack([y@M.T for y in Ys],1)    # time, set, bin
    if kind in ('white','mat','1/f'):
        K,pr={'white':(WH,None),'mat':(mat(np.geomspace(29/3600,24,9),np.geomspace(.001,25,13)),pubprior),'1/f':(fgrid(),fprior)}[kind]; d,e=run(o,Yb.reshape(len(Yb),-1),K,prior=pr); return d.reshape(len(d),-1,n),e.reshape(len(d),-1,n)
    for b in range(n):
        y=Yb[:,:,b]; sg=np.median(np.std(np.diff(y,axis=0),axis=0))/2**.5; ex=(A*g[b]*1e-6/sg,al,B*1e-6/sg,be)
        if kind=='rows': K=[(Two(ex),0.)]
        else: K=[(Tri(ex+(a,r)),0. if -11<=np.log(a*sg)<=-4 else -np.inf) for r in Rg for a in Ag]; K=[q for q in K if np.isfinite(q[1])]
        out.append(run(o,y,K))
    return np.stack([q[0] for q in out],2),np.stack([q[1] for q in out],2)
PAR[v]=(A,al,B,be); rng=np.random.default_rng(9); SIM=list(simrows(v,NS,rng,prepd=p)); Ms=[mk(s) for s in range(-6,7)]; M0=mk(0)
inj=o.Q[:,o.pos[1]][:,None]*200e-6   # 200 ppm dip at the second position
for kind in ('white','mat','1/f','rows','rows+mat'):
    d,e=model(kind,M0,[Y,Y+inj]+SIM); s=np.array([np.median(sc(d[1:,i],e[1:,i])) for i in range(d.shape[1]) if i!=1]); pull=np.sqrt(((d[0,2:]/e[0,2:])**2).mean()); fp=np.sqrt(((d[1:,2:]/e[1:,2:])**2).mean())
    if kind=='white': d0,e0=d[0,0],e[0,0]
    sh=[]
    for M in (Ms if kind!='rows+mat' else Ms[::3]): a,b=model(kind,M,[Y]); sh.append(np.median(sc(a[1:,0],b[1:,0])))
    r=e[0,0]/e0; print('  %-9s score data %.2f, over shifts %.2f sd %.2f | sims %.2f +- %.2f, P %.2f | sim pull rms: transit %.2f, fake %.2f | real err/white med %.2f range %.2f-%.2f, err med %.0f | depth shift vs white rms %.0f mean %+.0f max %.1f white err | injected 200: back %.0f +- %.1f'%(kind,s[0],np.mean(sh),np.std(sh),s[1:].mean(),s[1:].std(),(s[1:]>=s[0]).mean(),pull,fp,np.median(r),r.min(),r.max(),np.median(e[0,0]),(d[0,0]-d0).std(),(d[0,0]-d0).mean(),abs((d[0,0]-d0)/e0).max(),(d[2,1]-d[2,0]).mean(),(d[2,1]-d[2,0]).std()),flush=True)
# correlation of neighbouring bins' real depths expected from the row noise
a=np.stack([d[0,2:][:,i] for i in range(20)],1) if NS>30 else None
if a is not None: C=np.corrcoef(a.T); print('  sim correlation of neighbouring bins real depths',np.array([C[i,i+1] for i in range(19)]).round(2),'mean lag2 %.2f'%np.mean([C[i,i+2] for i in range(18)]))
