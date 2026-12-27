import numpy as np
z=np.load("N/fitprint.npz"); wv=z["wave"]; b,e=z["base"]; r=(z["d_pub"]-b)*1e6; s=np.hypot(e,z["e_pub"])*1e6; w=1/s; X=np.vander(wv-wv.mean(),2)
print("paper minus N weighted mean",round(np.sum(r*w**2)/np.sum(w**2),1))
D=lambda k:(z[k][0]-b)*1e6
def fit(cols,line=True):
    A=np.column_stack([D(c) for c in cols]+([X] if line else [])); p,_,_,_=np.linalg.lstsq(A*w[:,None],r*w,rcond=None); C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None])); q=r-A[:,:len(cols)]@p[:len(cols)]
    chi=np.sum(((r-A@p)*w)**2); sl,Cv=np.polyfit(wv,q,1,w=w,cov=True); print(("with line " if line else "no line   "),{c:f"{x:+.2f}+-{y**.5:.2f}" for c,x,y in zip(cols,p,C.diagonal())},f"chi2 {chi:.1f}/{len(r)-A.shape[1]} slope left {sl[0]:+.1f}+-{Cv[0,0]**.5:.1f} mean left {np.sum(q*w**2)/np.sum(w**2):+.1f}")
fit([]) 
for c in (["inc+0.3"],["a+1%"],["t0+30s"],["no LD"],["u1+0.05"],["u1+0.05","u2+0.05"],["inc+0.3","a+1%"],["inc+0.3","a+1%","t0+30s"],["inc+0.3","a+1%","u1+0.05","u2+0.05","t0+30s"]):
    fit(c); 
    if len(c)<3: fit(c,False)
