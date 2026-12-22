import numpy as np
from exc import *
import sys
V=["HD189733b_F322W2","HD209458b_F322W2","HD189733b_F444W","HD209458b_F444W","WASP-80b_F322W2","WASP-107b_F322W2","WASP-80b_F444W","WASP-107b_F444W","GJ3470b_F322W2","WASP-39b_F322W2"]
def noise(z,win):
    """white noise per column from residuals with the local common mode removed across columns; returns s [ppm] and time-red ratio"""
    r=z['res'].astype(float); W=z['W']; r=np.clip(r,-5*r.std(0),5*r.std(0)); h=hp(r.T,win)      # col,time
    # gain of hp on white noise per column
    I=np.zeros(301);I[150]=1; g=(hp(I,win)**2).sum()
    npar=4 if 'HD189' in v else 3
    var=h.var(1)*len(r)/(len(r)-npar)/g
    s=np.sqrt((W**2).sum(0)*var)*1e6
    # smooth s by local median to reduce scatter? keep
    d=np.diff(h,axis=1); vd=(d**2).mean(1)/2*1./g*1.0     # white part from adjacent differences
    return s,np.median(var/vd)
for v in V:
    z=load(v); y=z['dep']*1e6; W,res=z['W'],z['res'].astype(float); n=len(res)
    for win in (41,101):
        s,red=noise(z,win); g=clipv(hp(y,win)); m,b,e=lagf(y,s,win,g); gain=b[0]/(s[g]**2).mean(); ex=m-b
        # sliding filter, on the data and on simulated white residuals passed through the same fit
        A=None
        sh=list(range(n//10,n-n//10,max(1,n//40))); Wm=np.median(W,1)
        c=hp((np.array([np.roll(res,k,0).T@Wm for k in sh])*1e6).T,win)[g].var(0)
        # sim: white noise, same projection approximated by removing W-basis via residual-forming matrix of the median column
        T=z['T']; print(f"{v:17s} w{win:3d} clip {np.logical_not(g).sum():2d} var {m[0]:7.0f} white {b[0]:7.0f} red {red:.3f} -> excess var {ex[0]/gain:7.0f} sd {np.sign(ex[0])*abs(ex[0]/gain)**.5:5.0f}+-{e[0]/gain/2/max(1,abs(ex[0]/gain)**.5):3.0f} ppm ({ex[0]/e[0]:.1f}s); lag/lag0:"," ".join(f"{ex[k]/ex[0]:+.2f}" for k in range(1,7)),"err %.2f"%(e[1]/abs(ex[0])), "raw lag/e:"," ".join(f"{ex[k]/e[k]:+.1f}" for k in range(1,7)))
