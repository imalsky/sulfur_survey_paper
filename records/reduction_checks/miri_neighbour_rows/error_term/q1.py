from core import *
rng=np.random.default_rng(3); NS=300
for v in VIS:
    o=load(v); n=len(o.t); idx=[int(np.argmin(abs(o.fin-k))) for k in KF if np.min(abs(o.fin-k))<.01]; Ss=[setup(o,o.Q[:,i]) for i in idx]
    d,e=map(np.array,zip(*[amp(o,S,o.Y,o.sw) for S in Ss])); S0=setup(o,o.q0,tr=False); d0,e0=amp(o,S0,o.Y,o.sw)
    print('=====',v,'n slot',n,'white native/ptp %.3f'%np.median(o.snat/o.sptp),'r1',round(o.r1,1),'| LSQ fit err / production err (median) %.2f range %.2f-%.2f'%(np.median(e0/o.pe),(e0/o.pe).min(),(e0/o.pe).max()))
    for deg in (-1,0,1):
        z=z_of(d,e,deg) if deg>=0 else d/e; f=fac(z,deg); g=lambda i:np.sqrt((z[:,i]**2).sum()/len(z)/(10-(deg+1)/2))
        print('  deg',deg,'median %.2f rms %.2f'%(np.median(f),np.sqrt(np.mean(f**2))),'<7.5 %.2f >7.5 %.2f'%(g(blue),g(red)),'per pos',f.round(2))
    Y=rng.standard_normal((n,NS*20))*np.tile(o.sw,NS); sw=np.tile(o.sw,NS); dd,ee=map(np.array,zip(*[amp(o,S,Y,sw) for S in Ss])); K=len(idx)
    zz=z_of(dd.reshape(K,NS,20),ee.reshape(K,NS,20),1); f=fac(zz,1); md=np.median(f,0); rm=np.sqrt((f**2).mean(0)); b=np.sqrt((zz**2)[...,:10].sum(-1).mean(0)/9)/np.sqrt((zz**2)[...,10:].sum(-1).mean(0)/9)
    print('  WHITE sim: median-stat %.2f +- %.2f, rms-stat %.2f +- %.2f, 97.5pc of median %.2f; ratio blue/red bands 2.5-97.5pc %.2f-%.2f'%(md.mean(),md.std(),rm.mean(),rm.std(),np.percentile(md,97.5),*np.percentile(b,[2.5,97.5])))
    H=np.array([setup(o,o.Q[:,i],[o.r1])[0][0] for i in idx]); H/=np.linalg.norm(H,axis=1)[:,None]; r=H@H.T; print('  white overlap N_eff (variance estimate) %.1f of %d'%(K**2/(r**2).sum(),K),'fake err/real err',(np.median(e,1)/np.median(e0)).round(1))
