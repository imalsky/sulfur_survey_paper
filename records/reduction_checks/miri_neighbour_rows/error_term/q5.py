"""The pooled rule: extra = k x depth, in quadrature. Interval, visit jackknife, numbers per visit, against per-visit terms and the claim's factors; modes 'factor per visit' for the claim's values scored too."""
from core import *; from q3 import modes,nll; from q4lib import add
A={}
for v in VIS:
    o=load(v); z,_,_=modes(o); b=add(o,z); A[v]=(z,b[3],np.load(v+'.npz')['D0']*1e6,b,o)
ks=np.linspace(0,1.2e-2,601)
def L(v,x): z,e,D,_,_=A[v]; f2=1+(x/e)**2; return -.5*np.sum(np.log(f2)[None]+z**2/f2[None])
G=np.array([[L(v,k*A[v][2]) for k in ks] for v in VIS]); G-=G[:,:1]
def q(l): P=np.exp(l-l.max());P/=P.sum();c=np.cumsum(P);return ks[l.argmax()],*ks[np.searchsorted(c,[.025,.16,.84,.975])]
print('pooled k %.2f%% (95%% %.2f-%.2f, 68%% %.2f-%.2f)'%tuple(100*np.array(q(G.sum(0)))[[0,1,4,2,3]]),'gain %.1f'%G.sum(0).max(),'leave one visit out',[round(100*q(np.delete(G,i,0).sum(0))[0],2) for i in range(5)])
k=q(G.sum(0))[0]; CL={'WASP-107b':(1.83,2.22,1.27),'WASP-80b':(1.71,1.58,1.84),'WASP-39b':(1.23,1.29,1.08),'HD209458b':(1.19,1.41,.86),'HAT-P-12b':(1.06,1.27,.94)}
rm=lambda x:np.sqrt(np.mean(x**2)); tot=np.zeros(3)
for i,v in enumerate(VIS):
    z,e,D,b,o=A[v]; nf=lambda f:-.5*np.sum(np.log(f**2)[None]+z**2/(f**2)[None])+.5*np.sum(z**2)
    c1=nf(np.full(20,CL[v][0])); c2=nf(np.where(blue,CL[v][1],CL[v][2])); tot+=[G[i][np.argmin(abs(ks-k))],c1,c2]
    for lab,x in (('pooled',k*D),('own',b[0])):
        f=np.sqrt(1+(x/o.pe)**2); print('  %-10s %-6s add %3.0f ppm; production err 5-7.5 %.0f -> %.0f (x%.2f), 7.5-10 %.0f -> %.0f (x%.2f); all x%.2f'%(v,lab,x,np.median(o.pe[blue]),np.median(np.hypot(o.pe,x)[blue]),rm(f[blue]),np.median(o.pe[red]),np.median(np.hypot(o.pe,x)[red]),rm(f[red]),rm(f)))
    print('     lnL gain: pooled %.1f, own %.1f, claim one factor %.1f, claim 2-band %.1f'%(G[i][np.argmin(abs(ks-k))],G[i].max(),c1,c2))
print('sum: pooled, claim factor, claim two-band',tot.round(1))
