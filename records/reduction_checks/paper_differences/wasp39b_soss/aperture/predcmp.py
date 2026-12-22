"""Predicted against injected bias, order 1, worst case (light outside the 40-row mask stays): N B delta / F with N=35 rows, B the median level outside the mask of our star image."""
import numpy as np,sys; from numpy import interp
p=np.load("predict.npz"); s=np.load("star.npz"); y=np.arange(256)[:,None]; g=np.clip(np.minimum(y+.5,s["t1"]+17.5)-np.maximum(y-.5,s["t1"]-17.5),0,1); F=np.nansum(p["D"]*g,0); pr=35*np.nanmean(p["B"],0)/F*1e4*(1+.0225)
a,b=(np.load(f"inj_core_{k}_o1_lin.npz") for k in ("int","noint")); x=a["wave"]; w=p["wave"]; q=np.array([np.nanmedian(pr[(w>=u-.01*u/2)&(w<u+.01*u/2)]) for u in x])
for lo,hi in ((.85,1.),(1.,1.15),(1.15,1.3),(1.3,1.6),(1.6,2.07),(2.07,2.4),(2.4,2.8)): m=(x>=lo)&(x<hi); print(f"{lo}-{hi} um: predicted {np.nanmean(q[m]):+6.1f}  injected: second step on {a['d'][m].mean():+6.1f}, off {b['d'][m].mean():+6.1f}  (ppm of 10225)")
k=np.isfinite(q); print("correlation %.2f"%np.corrcoef(q[k],b["d"][k])[0,1])
