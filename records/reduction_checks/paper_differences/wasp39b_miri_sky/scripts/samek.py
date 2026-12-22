"""Fraction of the leftover each published curve lacks against our plain curve (0: all of it is there; 1: removed)."""
from lib import *
for k,n in(('Eur','Eureka!'),('SPA','SPARTA'),('Tib','Tiberius')):
    z=np.load(R/f'fit_{k}.npz'); s=slice(0,20); x,y,e=z['med'][s],z['same'][s],np.maximum(z['esame'][s],10)
    f=lambda i:(x[i]*y[i]/e[i]**2).sum()/(x[i]**2/e[i]**2).sum()
    rng=np.random.default_rng(1); b=[f(rng.integers(0,20,20)) for _ in range(4000)]; A=np.c_[x,np.ones(20)]/e[:,None]; q=np.linalg.lstsq(A,y/e,rcond=None)[0]; C=np.linalg.inv(A.T@A); ch=(((y/e-A@q)**2).sum()/18)**.5
    print('%-8s 5-10 um: removed fraction %+.2f +- %.2f (bin bootstrap); with a free offset %+.2f +- %.2f, offset %+.0f ppm; mean difference %+.0f ppm, rms %.0f'%(n,f(np.arange(20)),np.std(b),q[0],C[0,0]**.5*max(1,ch),q[1],y.mean(),y.std()))
