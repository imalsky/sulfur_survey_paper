"""One arm over the paper's window against the paper's three reductions, on their wide bins. teams2.py ROOT..."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
import numpy as np
from digit import spectra
sp=spectra()
def rebin(z,k,E):
    d,e=z[k]; o=[]
    for a,b in E: w=np.clip(np.minimum(z["hi"],b)-np.maximum(z["lo"],a),0,None)/(z["hi"]-z["lo"])/e**2; o.append(((w*d).sum()/w.sum(),w.sum()**-.5))
    return np.array(o).T*1e6
def slope(x,a,b):
    d=a[0]-b[0]; s=np.hypot(a[1],b[1]); p,C=np.polyfit(x,d,1,w=1/s,cov=True); r=d-np.polyval(p,x); return f"mean {d.mean():+6.1f} slope {p[0]:+6.1f} +- {C[0,0]**.5:4.1f} rms about line {r.std():4.0f}"
q=sp["main","nrs2"]; E=np.c_[q["lo"],q["hi"]]; x=E.mean(1); T={n:np.array([sp[n,"nrs2"]["d"],sp[n,"nrs2"]["e"]])*1e6 for n in("main","opt","tib")}; T["their mean"]=np.mean([T[n] for n in("main","opt","tib")],0)
for R in sys.argv[1:]:
    z=np.load(R+"/final.npz")
    for k in z.files:
        if "window" in k:
            for n,t in T.items(): print(R.split("/")[-1],f"{k:34s} - {n:10s}",slope(x,rebin(z,k,E),t))
