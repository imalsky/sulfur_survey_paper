import numpy as np
from exc import *
from exc2n import noise
def prep(v,win):
    z=load(v); y=hp(z['dep']*1e6,win)/np.median(z['dep']*1e6)*1e6; s,_=noise(z,v,win); s=s/np.median(z['dep'])
    from scipy.ndimage import median_filter as mf
    g=clipv(y)&(s<1.6*mf(s,61)); return z,y,s,g
def ml(y,s,g):
    """ML of white excess sd on inverse-variance; signed variance"""
    x=np.linspace(-(s[g].min()**2)*.8,(4*s[g].mean())**2,20001); 
    ll=np.array([-.5*np.sum(y[g]**2/(s[g]**2+a)+np.log(s[g]**2+a)) for a in x]); i=ll.argmax(); ok=x[ll>ll[i]-.5]; return x[i],(ok[-1]-ok[0])/2
if __name__=="__main__":
  win=41; V=["HD189733b_F322W2","HD209458b_F322W2","WASP-80b_F322W2","WASP-107b_F322W2","GJ3470b_F322W2","WASP-39b_F322W2","HD189733b_F444W","HD209458b_F444W","WASP-80b_F444W","WASP-107b_F444W"]
  D={v:prep(v,win) for v in V}
  gain=(np.random.default_rng(0).normal(size=20000)); gain=hp(gain,win).var()/gain.var()
  print("units: ppm of depth, i.e. fractional 1e-6. hp gain",gain)
  for v in V:
    z,y,s,g=D[v]; a,e=ml(y,s*gain**.5,g); d=np.median(z['dep']); a/=gain; e/=gain
    r=hp(np.clip(z['res'],-5*z['res'].std(0),5*z['res'].std(0)).T,win); c=[(r[:-k]*r[k:]).sum(1)/np.sqrt((r[:-k]**2).sum(1)*(r[k:]**2).sum(1)) for k in (1,2,3)]
    y0=y/np.sqrt(s**2*gain+max(a,0)); L=[np.mean((y0[:-k]*y0[k:])[g[:-k]&g[k:]]) for k in (1,2,3)]
    print(f"{v:17s} good {g.sum()} excess {np.sign(a)*abs(a)**.5*d:5.0f} ppm (var {a*d*d:7.0f}+-{e*d*d:5.0f}); fractional {np.sign(a)*abs(a)**.5/1e4:.2f}% ; noise lag corr in time residuals {np.mean(c[0]):+.3f} {np.mean(c[1]):+.3f} {np.mean(c[2]):+.3f}; depth lag corr {L[0]:+.3f} {L[1]:+.3f} {L[2]:+.3f} +-{1/g.sum()**.5:.3f}")
  print("cross, same detector column, by lag of B; value = covariance / (fractional), sqrt sign, and z")
  for A in V:
    for B in V:
      if V.index(B)<=V.index(A): continue
      za,ya,sa,ga=D[A]; zb,yb,sb,gb=D[B]; o=[]
      for lag in (-3,-2,-1,0,1,2,3):
        c,ia,ib=np.intersect1d(za['x'],zb['x']+lag,return_indices=True); k=ga[ia]&gb[ib]; ia,ib=ia[k],ib[k]; w=1/((sa[ia]**2+3e7)*(sb[ib]**2+1e7))
        q=(w*ya[ia]*yb[ib]).sum()/w.sum(); e=np.sqrt((w**2*ya[ia]**2*yb[ib]**2).sum())/w.sum(); o.append((q,q/e,len(c)))
      print(f"{A[:9]+A[-5:]:15s} x {B[:9]+B[-5:]:15s} n {o[3][2]} cov at lag0 {o[3][0]/1e8:+.4f} (%^2) z by lag -3..3:"," ".join(f"{q[1]:+.1f}" for q in o))
  # same wavelength, F322W2 against F444W
  for p in ("HD189733b","HD209458b"):
    za,ya,sa,ga=D[p+"_F322W2"]; zb,yb,sb,gb=D[p+"_F444W"]; o=[]
    for lag in range(-4,5):
        ib=np.array([abs(zb['w']-w).argmin() for w in za['w']])+lag; k=(za['w']>zb['w'][0]+.004)&(ib>=0)&(ib<len(zb['w'])); ia=np.flatnonzero(k); ib=ib[k]; k=ga[ia]&gb[ib]; ia,ib=ia[k],ib[k]; w=1/(sa[ia]**2*sb[ib]**2)
        q=(w*ya[ia]*yb[ib]).sum()/w.sum(); e=np.sqrt((w**2*ya[ia]**2*yb[ib]**2).sum())/w.sum(); o.append(q/e)
    print(p,"F322W2 vs F444W SAME WAVELENGTH",len(ia),"cols, z by lag -4..4"," ".join(f"{q:+.1f}" for q in o),"cov(lag0) err %.4f %%^2"%(e/1e8))
