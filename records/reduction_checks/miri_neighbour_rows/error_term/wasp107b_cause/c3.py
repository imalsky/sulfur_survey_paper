"""Score of the per-bin fits over every bin shift (rows) and bin width, data and simulated detector noise. argv: visit nsim"""
from b3 import *
import sys
v=sys.argv[1]; NS=int(sys.argv[2]); p=prep(v,30); f,F,W,D,w,X,fl,o1=p; o=load(v); z=np.load('rows_'+v+'.npz'); Y=z['Y']; nb=o.nb
if nb>1: m=len(Y)//nb*nb; Y=Y[:m].reshape(m//nb,nb,-1).mean(1)
rng=np.random.default_rng(8); SIM=list(simrows(v,NS,rng,prepd=p)); base=np.arange(5,10.01,.25); xe=np.interp(-base,-w,X.astype(float))   # edges in detector rows (row falls with wavelength)
def binned(edges):
    M=np.stack([np.where((X>b)&(X<=a),fl,0) for a,b in zip(edges[:-1],edges[1:])]); return M/M.sum(1,keepdims=True)
res=[]
def go(tag,M):
    n=len(M); d,e=run(o,np.concatenate([Y@M.T]+[s@M.T for s in SIM],1),mat(np.geomspace(29/3600,24,9),np.geomspace(.001,25,13)),prior=pubprior); d0,e0=run(o,np.concatenate([Y@M.T]+[s@M.T for s in SIM],1),WH)
    q=np.array([np.median(sc(d[1:,i:i+n],e[1:,i:i+n])) for i in range(0,d.shape[1],n)]); q0=np.array([np.median(sc(d0[1:,i:i+n],e0[1:,i:i+n])) for i in range(0,d.shape[1],n)])
    res.append((tag,q[0],q[1:].mean(),q[1:].std(),q0[0],q0[1:].mean(),q0[1:].std())); print('%-10s %-26s n %2d GP data %.2f sim %.2f +- %.2f | white data %.2f sim %.2f +- %.2f'%((v,tag,n)+res[-1][1:]),flush=True)
M=group(w,fl); go('production',M)
for s in (-3,-2,-1,1,2,3): go('all edges %+d row'%s,binned(np.round(xe-.001)+s))
rng=np.random.default_rng(1)
for q in range(12): go('each edge random -2..2 #%d'%q,binned(np.round(xe-.001)+rng.integers(-2,3,21)))
S=np.stack([np.where(abs(w-c)<.25,fl*np.cos(np.pi*(w-c)/.5)**2,0) for c in lam]); S/=S.sum(1,keepdims=True); go('soft edges, FWHM .25',S)
r=np.array([q[1:] for q in res[1:19]]); print(v,'18 shifted sets: GP data mean %.2f sd %.2f range %.2f-%.2f, sim mean %.2f; white data %.2f sd %.2f sim %.2f'%(r[:,0].mean(),r[:,0].std(),r[:,0].min(),r[:,0].max(),r[:,1].mean(),r[:,3].mean(),r[:,3].std(),r[:,4].mean()))
