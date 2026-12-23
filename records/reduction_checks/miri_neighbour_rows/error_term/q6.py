"""Extra term k x depth x (rows/7)^-p: does it fall with rows per bin? Pooled k, all visits."""
from core import *; from q3 import modes; from q4lib import add
A={}
for v in VIS: o=load(v); z=modes(o)[0]; n=np.load(v+'.npz'); A[v]=(z,add(o,z)[3],n['D0']*1e6,n['nr'])
print('rows per bin',A['WASP-39b'][3])
ks=np.linspace(1e-4,1.2e-2,400)
for p in (0,.5,1):
    G=np.array([[(lambda f2:-.5*np.sum(np.log(f2)[None]+z**2/f2[None])+.5*np.sum(z**2))(1+(k*D*(nr/7)**-p/e)**2) for k in ks] for z,e,D,nr in A.values()]); s=G.sum(0); i=s.argmax()
    lo=sum(G[j][np.delete(G,j,0).sum(0).argmax()] for j in range(5)); print('p',p,'k at 7 rows %.2f%%'%(100*ks[i]),'gain %.1f, leave one visit out %.1f, per-visit k %.1f'%(s[i],lo,G.max(1).sum()),G[:,i].round(1))
    if p==.5:
        for v,(z,e,D,nr) in A.items(): x=ks[i]*D*(nr/7)**-.5; pe=np.load(v+'.npz')['pe']; f=np.sqrt(1+(x/pe)**2); print('  ',v,'add ppm %.0f at 5 um, %.0f at 7.4, %.0f at 9.9; factor <7.5 %.2f >7.5 %.2f'%(x[0],x[9],x[-1],np.sqrt(np.mean(f[:10]**2)),np.sqrt(np.mean(f[10:]**2))))
