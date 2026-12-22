import numpy as np
from exc import hp
from cc import prep
rng=np.random.default_rng(3)
for v in ("HD189733b_F322W2","HD209458b_F322W2","HD189733b_F444W","HD209458b_F444W"):
    z,y,s,g=prep(v,41); d=np.median(z['dep']); y0=z['dep']*1e6; s0=s*d; i=np.arange(len(y0)); fill=np.where(g,y0,np.interp(i,i[g],y0[g])); cut=(i>=0)
    for nb,win in ((1,101),(4,101),(16,151),(33,201)):
        w=np.where(g,1/(s0**2+(.0038*d*1e6)**2),1e-12); n=len(w)//nb*nb; W=w[:n].reshape(-1,nb)
        f=lambda q:(hp(q,win)[:n].reshape(-1,nb)*W).sum(1)/W.sum(1); q0=np.where(g,1.,0.)
        a=f(fill); S=np.array([f(rng.normal(size=len(s0))*s0*q0) for _ in range(400)]); U=np.array([f(rng.normal(size=len(s0))*q0) for _ in range(400)])
        k=np.where(g,1,0)[:n].reshape(-1,nb).mean(1)>.5; k&=abs(a-np.median(a))<5*1.48*np.median(abs(a-np.median(a)))
        c=(np.mean(a[k]**2)-S[:,k].var())/U[:,k].var(); e=np.mean(a[k]**2)*(2/k.sum())**.5/U[:,k].var()
        print(f"{v} {nb:2d} cols: observed sd {a[k].std():.1f}, noise {S[:,k].std():.1f}; excess per column {np.sign(c)*abs(c)**.5:.0f} (var {c:.0f}+-{e:.0f}); excess in the bin {np.sign(c)*(abs(c)*U[:,k].var())**.5:.1f} ppm, bins {k.sum()}")
