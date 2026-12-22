import numpy as np
from exc import hp, clipv
from cc import prep, ml
G0=.9452
rng=np.random.default_rng(3)
for v in ("HD189733b_F322W2","HD209458b_F322W2","HD189733b_F444W","HD209458b_F444W"):
    z,y,s,g=prep(v,41); d=np.median(z['dep']); y0=z['dep']*1e6; s0=s*d
    print(v,"column noise",np.median(s0).round())
    for nb,win in ((1,101),(4,101),(16,151),(33,201)):
        w=np.where(g,1/(s0**2+(.0038*d*1e6)**2),0)
        f=lambda q:( lambda h:(h[:len(h)//nb*nb].reshape(-1,nb)*w[:len(h)//nb*nb].reshape(-1,nb)).sum(1)/w[:len(h)//nb*nb].reshape(-1,nb).sum(1))(hp(np.where(g,q,0),win))
        yy=y0-np.interp(np.arange(len(y0)),np.flatnonzero(g),(y0)[g]); fill=np.where(g,y0,np.interp(np.arange(len(y0)),np.flatnonzero(g),y0[g]))
        a=f(fill); W=1 
        sims=np.array([f(rng.normal(size=len(s0))*s0) for _ in range(300)]); unit=np.array([f(rng.normal(size=len(s0))) for _ in range(300)])
        c=(np.var(a)-(sims.var(1)).mean())/unit.var(1).mean(); e=(sims.var(1)).std()*np.var(a)/sims.var(1).mean()/unit.var(1).mean()
        print(f"  bins of {nb:2d} columns: observed sd {a.std():.0f}, noise {sims.std(1).mean():.0f}; equivalent excess per column {np.sign(c)*abs(c)**.5:.0f} (var {c:.0f}+-{e:.0f}); in the bin {np.sign(c)*(abs(c)/nb)**.5:.1f} ppm")
    cn=z['cnt']; m=np.median(cn[g]); 
    for lab,k in (("bright half",g&(cn>m)),("faint half",g&(cn<=m))): a,e=ml(y*d,s0*G0**.5,k); print("  ",lab,"median counts",np.median(cn[k]).round(),"excess var %.0f+-%.0f"%(a/G0,e/G0),"%.2f%%"%(np.sign(a)*abs(a/G0)**.5/d/1e4))
import runpy
# regression null using only good columns
for v in ("HD189733b_F322W2","HD209458b_F322W2","HD209458b_F444W"):
    q=np.load(f"lin_{v}.npz"); z,ys,s,g=prep(v,41); nv=(s/1e4)**2*G0; yl=q['yl'];c=q['yl']-q['yf']; g=g&clipv(yl)&clipv(q['yf'])&clipv(c); c=np.where(g,c,0); yl=np.where(g,yl,0); w=1/(nv+.15)
    F=lambda a:(w*yl*a).sum()/(w*a*a*g).sum()**.5; n=[F(np.roll(c,k)) for k in list(range(-300,-4))+list(range(5,300))]; print(v,"z of slope on reference pixel term %.1f; null sd %.2f max %.1f"%(F(c),np.std(n),np.max(np.abs(n))))
