"""WASP-107b MIRI: slopes between published columns and ours; jackknife; the odd bins."""
import numpy as np, pandas as pd
R="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_pass_bar_traces/wasp107b/"
r=pd.read_csv(R+"refs_dyrek_three.csv"); w=pd.read_csv(R+"refs_welbanks.csv"); p=pd.read_csv(R+"rows.csv") if False else None
e=np.loadtxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_MIRI_LRS/mirimage/bins_pub.txt"); x=e.mean(1)
q=pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv"); q=q.iloc[[int(np.flatnonzero((abs(q.wave_low-lo)<1e-5)&(abs(q.wave_hig-hi)<1e-5))[0]) for lo,hi in e]]; pd_=q["rp/rs"].values**2*1e6
i=[int(np.argmin(abs(r.eureka_ppm.values-v)+1e3*(abs(r.wave.values-a)>.2))) for v,a in zip(pd_,x)]; print("largest depth mismatch in the match",abs(r.eureka_ppm.values[i]-pd_).max()); r=r.iloc[i].reset_index(drop=True); print("bin match max offset",abs(r.wave-x).max(),"bins",len(x),x[0],x[-1])
S={k:(r[k+"_ppm"].values.astype(float),r[k+"_err_ppm"].values.astype(float)) for k in ("eureka","cascade","teatro")}
S["welbanks"]=(np.interp(x,w.wave,w.depth_ppm),np.interp(x,w.wave,w.err_ppm)); print("welbanks grid",w.wave.values[:3],w.half_width.values[:2])
for n in ("ctrl","lin","jump2pt","rscd4","dyrek_s1","dyrek_s1_fit","dyrek_s13b","dyrek_s13_fit","lin_dyrekall"):
    c=pd.read_csv(R+f"stage13/mcmc_{n}.csv").sort_values("ch"); S[n]=(c.depth.values*1e6,c.err.values*1e6)
def sl(a,b,m=None):
    m=np.ones(len(x),bool) if m is None else m; d=(S[a][0]-S[b][0])[m]; s=np.hypot(S[a][1],S[b][1])[m]; xx=x[m]-x[m].mean(); A=np.c_[np.ones(m.sum()),xx]/s[:,None]; C=np.linalg.inv(A.T@A); c=C@A.T@(d/s); q=(((d-c[0]-c[1]*xx)/s)**2).sum()/(m.sum()-2); return c[0],np.sqrt(C[0,0]),c[1],np.sqrt(C[1,1]),q
pub=["eureka","cascade","teatro","welbanks"]
print("a - b: offset, slope +- formal err, scaled err, chi2/dof")
def show(a,b): o,oe,s,se,q=sl(a,b); lo=[sl(a,b,x>=5.3)[2],sl(a,b,x<=9.5)[2]]; print(f"{a:>14}-{b:<9} off {o:+7.1f}  slope {s:+6.1f} +-{se:5.1f} (scaled {se*np.sqrt(q):4.1f}) chi2 {q:4.2f}  slope >5.3um {lo[0]:+6.1f}, <9.5um {lo[1]:+6.1f}")
for a in range(4):
    for b in range(a+1,4): show(pub[a],pub[b])
for n in list(S)[4:]:
    for b in pub: show(n,b)
print("\nodd bins, value minus the mean of the other published columns after each column's median offset")
for t in (5.09,7.62):
    k=int(np.argmin(abs(x-t))); print(f"{x[k]:.3f}",{n:(round(S[n][0][k]),round(S[n][1][k])) for n in S})
D=np.array([S[n][0]-np.median(S[n][0]) for n in pub[:3]]); 
for j,n in enumerate(pub[:3]):
    o=D[[q for q in range(3) if q!=j]].mean(0); z=(D[j]-o); s=1.4826*np.median(abs(z-np.median(z))); print(n,"residual robust sd",round(s),"worst bins",[(round(x[q],2),round(z[q]),round(z[q]/s,1)) for q in np.argsort(-abs(z))[:4]])
