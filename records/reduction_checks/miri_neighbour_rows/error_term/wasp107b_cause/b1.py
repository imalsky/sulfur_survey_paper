from flk import *
import time
rng=np.random.default_rng(1)
x=sim1f(4096,.0018,1.,1.,200,rng); 
import numpy as np
F=abs(np.fft.rfft(x*np.hanning(4096)[:,None],axis=0))**2*2*.0018/4096/.375; f=np.fft.rfftfreq(4096,.0018); print('sim PSD*f (1 expected)',[(F[(f>a)&(f<2*a)].mean(1)*f[(f>a)&(f<2*a)]).mean().round(2) for a in (1,4,16,64)])
k=flicker(1.,1.); w=2*np.pi*f[1:]; P=k.get_psd(w)*np.sqrt(2*np.pi)*2; print('kernel PSD*f',[(P[(f[1:]>a)&(f[1:]<2*a)]*f[1:][(f[1:]>a)&(f[1:]<2*a)]).mean().round(2) for a in (.2,1,4,16,64)])
for v in VIS:
    o=load(v); T=time.time()
    for nm,K,pr in (('white',WH,None),('mat',mat(),pubprior),('1/f al=1',fgrid(),fprior),('1/f al .6-1.4',fgrid((.6,.8,1.,1.2,1.4)),fprior),('al=.75',fgrid((.75,)),fprior)):
        d,e,(P,L)=run(o,o.Y,K,prior=pr,keepP=True); s=sc(d[1:],e[1:])
        if nm=='white': e0=e[0]; d0=d[0]
        b=L[0].max(0); lw=np.log(np.exp(L[0]-b).mean(0))+b
        if nm=='white': lw0=lw; print()
        print('%-10s %-14s median %.2f'%(v,nm,np.median(s)),s,'real err/white med %.2f range %.2f-%.2f'%(np.median(e[0]/e0),(e[0]/e0).min(),(e[0]/e0).max()),'depth shift rms %.0f'%(d[0]-d0).std(),'sum ln evidence vs white %.1f'%(lw-lw0).sum())
        if nm=='1/f al=1': g=np.array([p[0] for p,_ in K]); sg=np.std(np.diff(o.Y,axis=0),axis=0)/2**.5*1e6; print('    amp ppm h^.5 post median',np.array([g[np.searchsorted(np.cumsum(P[0][:,i]),.5)]*sg[i] for i in range(20)]).round(0),'err',e[0].round(0))
    print('  %.0f s'%(time.time()-T),flush=True)
