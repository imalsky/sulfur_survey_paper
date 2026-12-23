from my import *
from numpy import pi
hs=h*3600; T=np.stack([f(2*pi*hs/p) for p in (392.9,196.4) for f in (np.sin,np.cos)],1); A=np.stack([q0,np.ones(n),x]+list(T.T),1); c=np.linalg.lstsq(A,Y,rcond=None)[0]
print('393 s amplitude ppm',(np.hypot(c[3],c[4])*sg*1e6).round(0)); base=[0,1,2]
for nm,D in (('data',Y),('393+196 s sinusoids removed',Y-T@c[3:])):
    R=rhs(D); W=prior('gp.py',sg); F0=fit(R,0,[1,2]); g0=marg(F0,W); w0=wm(F0); g=np.array([marg(fit(R,4+i,base),W)[:2] for i in pos]); w=np.array([wm(fit(R,4+i,base)) for i in pos])
    P=g0[2]; pr=P.sum((1,2)); print(nm,'white %.2f GP %.2f'%(np.median(scat(w[:,0]*sg,w[:,1]*sg)),np.median(scat(g[:,0]*sg,g[:,1]*sg))),'real err ratio %.2f'%np.median(g0[1]/w0[1]),'rho s',np.array([RHO[np.searchsorted(np.cumsum(pr[:,i]),.5)]*3600 for i in range(20)]).round(0),'lnL gain',(F0[2].max((0,1,2))-F0[2][0,0].max(0)).round(0))
