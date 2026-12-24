"""HAT-P-12b MIRI: what the out-of-transit light alone says about the baseline under the transit. Band flux 5-10 um, weights of the CASCADe comparison."""
import numpy as np
src=open("steps.py").read().split("SYS=f/TR")[0]; exec(src)
W=1/(EC**2+120**2); W/=W.sum(); wl=(W[:,None]*f).sum(0); wl/=np.median(wl[-200:]); h=(t-o["t0_bmjd"])*24
oot=TR[12]>=1-1e-9; inT=np.logical_not(oot); ing,eg=h[inT][0],h[inT][-1]; print("transit from %.2f to %.2f h"%(ing,eg))
def slope(g):
    x=h[g]-h[g].mean(); y_=(wl[g]/wl[g].mean()-1)*1e6; c=np.polyfit(x,y_,1); r=y_-np.polyval(c,x); b=r[:len(r)//30*30].reshape(-1,30).mean(1); s=max(r.std(),b.std()*30**.5); return c[0],s/np.sqrt((x**2).sum())
for cut in (0.5,1.0,1.3,1.4,1.8): print("pre-transit slope after a cut of %.1f h: %+.0f +- %.0f ppm/h"%(cut,*slope((h>h[0]+cut)&(h<ing))))
print("post-transit slope: %+.0f +- %.0f ppm/h"%slope(h>eg))
def pred(g,kind):
    x=h-h[0]; best=None
    for tau in (np.geomspace(.1,12,60) if "exp" in kind else [1]):
        A=[np.ones_like(x),x]; A+= [np.exp(-x/tau)] if "exp" in kind else []; A+=[x**2,x**3] if kind=="cubic" else ([x**2] if kind=="quad" else [])
        A=np.array(A).T; c=np.linalg.lstsq(A[g],y_all[g],rcond=None)[0]; r=y_all[g]-A[g]@c
        if best is None or r@r<best[0]: best=(r@r,A@c,tau)
    return best
mid=abs(h)<abs(ing)*.9; rng=np.random.default_rng(1); y_all=wl.copy()
for cut in (0.5,1.3):
    g=oot&(h>h[0]+cut); P0={k:pred(g,k) for k in("line","line+exp","quad","cubic")}
    for k in P0:
        r=(y_all-P0[k][1])[g]; b=r[:len(r)//30*30].reshape(-1,30).mean(1); chi=(b**2).sum()/(np.diff(wl).std()/2**.5/30**.5)**2
        print("cut %.1f h %-9s star under transit minus line %+5.0f ppm | binned chi2 %.0f for %d%s"%(cut,k,1e6*(P0[k][1]-P0["line"][1])[mid].mean(),chi,len(b),"  tau %.2f h"%P0[k][2] if "exp" in k else ""))
    res=(wl-P0["line+exp"][1])[g]; nb=len(t)//30; o_=[]
    for _ in range(200):
        z_=np.concatenate([res[i:i+30] for i in rng.integers(0,g.sum()-30,nb+2)])[:len(t)]
        y_all=P0["line+exp"][1]+z_; o_.append(1e6*(pred(g,"line+exp")[1]-pred(g,"line")[1])[mid].mean())
    y_all=wl.copy(); print("   block-bootstrap error of (exp - line): %.0f"%np.std(o_))
