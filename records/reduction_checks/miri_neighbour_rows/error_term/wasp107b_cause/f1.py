"""How much the GP score moves with the bin edges in pure detector noise; mode shares; extra start and end trims"""
from b3 import *
import sys
v=sys.argv[1]; NS=24; p=prep(v,30); f,F,W,D,w,X,fl,o1=p; o=load(v); z=np.load('rows_'+v+'.npz'); Y=z['Y']; nb=o.nb
if nb>1: m=len(Y)//nb*nb; Y=Y[:m].reshape(m//nb,nb,-1).mean(1)
b0=((w-5)/.25).astype(int); br=np.array([X[b0==0].max()+.5]+[X[b0==i].min()-.5 for i in range(20)]); G=mat(np.geomspace(29/3600,24,9),np.geomspace(.001,25,13))
def mk(s):
    b=np.clip(br+s,X.min()-.5,X.max()+.5); M=np.stack([np.where((X<a)&(X>c),fl,0.) for a,c in zip(b[:-1],b[1:])]); M=M[M.sum(1)>0]; return M/M.sum(1,keepdims=True)
S=[Y]+list(simrows(v,NS,np.random.default_rng(21),prepd=p)); R=[]
for s in range(-6,7):
    M=mk(s); n=len(M); d,e=run(o,np.concatenate([y@M.T for y in S],1),G,prior=pubprior); R.append([np.median(sc(d[1:,i:i+n],e[1:,i:i+n])) for i in range(0,d.shape[1],n)])
R=np.array(R); q=R[:,1:]; print(v,'13 shifts: data mean %.2f sd %.2f, production minus mean %+.2f | sims: mean over shifts %.2f +- %.2f, P(>= data mean) %.2f; sd within one sim %.2f; P(production minus own mean >= data) %.2f'%(R[:,0].mean(),R[:,0].std(),R[6,0]-R[:,0].mean(),q.mean(),q.mean(0).std(),(q.mean(0)>=R[:,0].mean()).mean(),q.std(0).mean(),((q[6]-q.mean(0))>=R[6,0]-R[:,0].mean()).mean()),flush=True)
h=o.h;n=o.n; A=np.stack([o.q0,np.ones(n),h-h.mean()]+([np.exp(-r/24*h) for r in (20,60)] if o.ramp else []),1); 
M0=mk(0); 
for nm,base in (('cosines orthogonal to transit, line, ramp',A),('cosines orthogonal to line only',A[:,1:3])):
    q=np.linalg.qr(base)[0]; C=np.stack([np.cos(np.pi*k*(np.arange(n)+.5)/n) for k in range(1,41)],1); C=C-q@(q.T@C); Qc=np.linalg.qr(C)[0]; sh=[]
    for y in S:
        yb=y@M0.T; yb=yb-yb.mean(1,keepdims=True); r=[]
        for j in o.pos:
            wv=np.linalg.pinv(np.concatenate([o.Q[:,[j]],A],1))[0]; r.append(((((wv@Qc)[:,None]*(Qc.T@yb))**2).sum(1)[:2].sum(), (((wv@Qc)[:,None]*(Qc.T@yb))**2).sum()))
        r=np.array(r); sh.append(r[:,0].sum()/r[:,1].sum())
    print('  share of fake-dip power in the 2 slowest modes,',nm,': data %.2f sims %.2f +- %.2f'%(sh[0],np.mean(sh[1:]),np.std(sh[1:])))
for nm,k in (('as is',h>=0),('1 h more off the start',h>=1),('0.5 h off the end',h<=h[-1]-.5)):
    u=type(o)(); u.__dict__.update(o.__dict__); u.h=h[k]-h[k][0]; u.n=k.sum(); u.q0=o.q0[k]; u.Q=o.Q[k]; ps=[j for j,x in zip(o.pos,o.k) if -1.01<x<1.01]
    d,e=run(u,o.Y[k],mat(),prior=pubprior,pos=ps); d2,e2=run(u,o.Y[k],WH,pos=ps); print('  %-24s |k|<=1: white %.2f GP %.2f'%(nm,np.median(sc(d2[1:],e2[1:])),np.median(sc(d[1:],e[1:]))),flush=True)
