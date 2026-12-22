import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import cmp_depth as C
a=np.load(HERE+'/bgvar_depths.npy'); b=np.load(HERE+'/cmp_depth.npy'); lam=a[:,0]
ts,ws,ss,es,ms,xs=C.load(C.SV); edges=np.arange(0.86,2.82,0.04); fcol=[]
for lo,hi in zip(edges[:-1],edges[1:]):
    g=(ws>=lo)&(ws<hi)&np.all(np.isfinite(ss),0)&np.all(ms==0,0); fcol.append(ss[:,g].sum(1).mean()/g.sum())
x=a[:,1]*35/np.array(fcol); y=a[:,2]-a[:,1]; w=1/b[:,2]**2
d=np.sum(w*x*y)/np.sum(w*x*x); r=y-d*x; chi=np.sum(w*r**2); se=1/np.sqrt(np.sum(w*x*x))*np.sqrt(chi/(len(y)-1))
print('delta = %.3f +- %.3f e/s per aperture pixel (chi2/dof %.2f)'%(d,se,chi/(len(y)-1)))
