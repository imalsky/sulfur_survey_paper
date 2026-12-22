import numpy as np, sys
from tm import *
from exc import hp
import time
def acf(y,n=4): return [np.mean(y[:-k]*y[k:])/np.mean(y*y) for k in range(1,n)]
for v,pl in (("HD189733b","HD189733b"),("HD209458b","HD209458b")):
  z={f:np.load(f"d_{v}_{f}.npz") for f in ("F322W2","F444W")}
  for T in (800,1100):
   for Pc in (10.,3e-3):
    X=dict(H2O=1.2e-3,CO=1.3e-3,CO2=2e-6)
    if "H2S" in O: X["H2S"]=8e-5
    if "CH4" in O: X["CH4"]=1e-6
    t=time.time(); nu,d,H=model(pl,T,X,Pc)
    for f in z:
        w=z[f]['w']
        for fw in (0.,1.5,2.0):
            c=cols(nu,d,w,fw)*1e6; y=hp(c,41); k=len(c)//25*25; b=c[:k].reshape(-1,25).mean(1)
            print(f"{v} {f} T{T} Pcl {Pc:g} H {H/1e5:.0f}km fwhm {fw}: depth {c.mean():.0f}, R~100 bin sd {b.std():.0f}, column sd hp41 {y.std():.1f} ppm = {y.std()/c.mean()*100:.3f}% ; acf",np.round(acf(y),2),"native sd %.0f"%(d.std()*1e6))
    np.savez(f"m_{v}_T{T}_P{Pc:g}.npz",nu=nu,d=d); print(time.time()-t,flush=True)
