from my import *
from scipy.linalg import cho_factor,cho_solve
R=rhs(Y); base=[0,1,2]; b=4; d=abs(h[:,None]-h[None])
for i in (pos[0],pos[4]):
  F=fit(R,4+i,base)
  for ir,ia,q in ((3,10,5),(6,10,5),(8,12,10),(9,14,2),(0,0,5)):
    s=3**.5*d/RHO[ir]; K=np.eye(n)+AMP[ia]**2*(1+s)*np.exp(-s); A=np.stack([Q[:,i],q0,np.ones(n),x,np.exp(-RT[q]*h)],1); cf=cho_factor(K,lower=True); KA=cho_solve(cf,A); M=A.T@KA; w=np.linalg.solve(M,KA.T@Y); r=Y-A@w; rs=(r*cho_solve(cf,r)).sum(0); nu=n-5
    L=-nu/2*np.log(rs/nu)-np.log(np.diag(cf[0])).sum()-.5*np.linalg.slogdet(M)[1]
    print('rho %.3f h amp %.3f: est diff/err %.1e  err ratio-1 %.1e  dlnL %.1e'%(RHO[ir],AMP[ia],*[np.abs(k).max() for k in ((w[0]-F[0][ir,ia,q])/np.sqrt(F[1][ir,ia,q]),np.sqrt(np.linalg.inv(M)[0,0]*rs/nu/F[1][ir,ia,q])-1,L-F[2][ir,ia,q])]))
