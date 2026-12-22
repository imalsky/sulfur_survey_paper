import json,numpy as np
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/blank/"; J=[d for d in json.load(open(B+"res.json")) if "KELT" not in d["target"] and "ZZ" not in d["target"]]
E=np.array([d["e"] for d in J]); EF=np.array([d["ef"] for d in J]); V=np.array([d["er"] for d in J]); L=np.array([d["side"] for d in J]); T=np.array([d["tint"] for d in J]); n=len(J); rng=np.random.default_rng(2)
pre=np.array([bool(d["star"]) and d["star"][0][0]>0 for d in J]); dt=np.array([-d["star"][0][0] if d["star"] else np.nan for d in J])
def fit(y,v,X): 
    w=1/np.hypot(v,.08); A=X*w[:,None]; c,*_=np.linalg.lstsq(A,y*w,rcond=None); return c
def boot(y,v,X): return np.array([fit(y[k],v[k],X[k]) for k in (rng.integers(0,n,n) for _ in range(1000))]).std(0)
print("n",n,"model: excess% = s + 100*A/(side*Tint) ; also with + C/side (an additive rate that does not follow the sky)")
for nm,Q in (("no flat",E),("flat",EF)):
    for i,b in enumerate(("222-241","242-261","262-289","290-319","320-379")):
        x=100/(L[:,i]*T); X=np.column_stack([np.ones(n),x]); X3=np.column_stack([np.ones(n),x,100/L[:,i]]); c=fit(Q[:,i],V[:,i],X); e=boot(Q[:,i],V[:,i],X); c3=fit(Q[:,i],V[:,i],X3); e3=boot(Q[:,i],V[:,i],X3); r=Q[:,i]-X@c
        k=T>8; print("%-8s %s s %.2f+-%.2f%% A %.2f+-%.2f DN rms %.2f (raw %.2f) | 3-term s %.2f+-%.2f C %.2f+-%.2f DN/s | pre-star mean resid %.2f n %d | WASP-39 obs2 resid %.2f | Tint>8 s: "%(nm,b,c[0],e[0],c[1],e[1],r[T>1.5].std(),Q[T>1.5,i].std(),c3[0],e3[0],c3[2],e3[2],np.average(r[pre],weights=1/(V[pre,i]**2+.0064)),pre.sum(),r[[d["target"]=="WASP-39" for d in J]][0])," ".join("%s %.2f"%(J[q]["target"][:9],Q[q,i]) for q in np.where(k)[0]))
