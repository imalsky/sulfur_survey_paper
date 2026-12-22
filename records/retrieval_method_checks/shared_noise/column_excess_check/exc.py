import numpy as np
from scipy.signal import savgol_filter as sg
rng=np.random.default_rng(1)
def hp(v,win): return v-sg(v,win,2,axis=0,mode='interp')
def load(v): return np.load(f"d_{v}.npz")
def clipv(y):  # flag outlier columns
    z=(y-np.median(y))/np.sqrt(np.median((y-np.median(y))**2)/.455); return abs(z)<5
def lagf(y,s,win,good,nl=8,nsim=400):
    """pair-averaged lag products of hp(y) minus the mean of the same quantity in white-noise sims; ppm2"""
    def L(v):
        h=hp(v,win); g=good if v.ndim==1 else good[:,None]; h=np.where(g,h,0); o=[]
        for k in range(nl):
            a,b=h[:len(h)-k],h[k:]; n=(good[:len(h)-k]&good[k:]).sum(); o.append((a*b).sum(0)/n)
        return np.array(o)
    m=L(y); sim=L(rng.normal(size=(len(y),nsim))*s[:,None]); return m,sim.mean(1),sim.std(1)
if __name__=="__main__":
  V=["HD189733b_F322W2","HD209458b_F322W2","HD189733b_F444W","HD209458b_F444W","WASP-80b_F322W2","WASP-107b_F322W2","WASP-80b_F444W","WASP-107b_F444W","GJ3470b_F322W2","WASP-39b_F322W2"]
  for v in V:
    z=load(v); y=z['dep']*1e6; s=np.sqrt(z['nv'])*1e6; W,res=z['W'],z['res']; n=len(res)
    # empirical noise: transit filter slid over the residuals (circular shift)
    sh=range(n//10,n-n//10,max(1,n//40)); q=np.array([[ (W[:,i]*np.roll(res[:,i],k)).sum()*1e6 for i in range(len(y))] for k in sh])
    for win in (41,101):
        g=clipv(hp(y,win)); m,b,e=lagf(y,s,win,g); emp=np.array([hp(a,win)[g].var() for a in q])
        gain=(b[0]/ (s[g]**2).mean())
        ex=(m-b); print(f"{v:17s} w{win:3d} clip {np.logical_not(g).sum():2d} var {m[0]:7.0f} white {b[0]:6.0f} shifted {emp.mean():6.0f}+-{emp.std():4.0f} -> excess sd {np.sign(ex[0])*abs(ex[0]/gain)**.5:5.0f} ppm ({ex[0]/e[0]:.1f}s); lag excess/lag0:"," ".join(f"{ex[k]/ex[0]:+.2f}" for k in range(1,7)),"err %.2f"%(e[1]/ex[0]))
    h=[hp(a*1e6,41) for a in z['half']]; print("    half1xhalf2 cov (win41)",round(np.mean((h[0]*h[1])[g])))
