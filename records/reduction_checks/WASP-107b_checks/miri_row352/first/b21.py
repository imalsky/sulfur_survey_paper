"""The pass bar of compare.py with the cause taken out: row 352 used in our bin (production emcee values, bin 13 moved by the paired least-squares change), and with corrected errors."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *; from scipy.stats import norm, binom
L=load("WASP-107b"); E=L["edges"]; pr=L["prod"].copy(); p=pd.read_csv(P+"records/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv"); j=[int(np.argmin(abs(p.wave_low-a))) for a in E[:,0]]; p=p.iloc[j]; D=(p["rp/rs"]**2*1e6).to_numpy(); e=(1e6*p["rp/rs"]*(p["rp/rs_err_low"]+p["rp/rs_err_hih"])).to_numpy(); w=E.mean(1)
def bar(d,s,e=e,D=D):
    g=np.hypot(s,e); o=np.sum((d-D)/g**2)/np.sum(1/g**2); r=(d-o-D)/g; x=w-w.mean(); c,cv=np.polyfit(x,d-o-D,1,w=1/g,cov="unscaled"); c2=np.sum(((d-o-D-np.polyval(c,x))/g)**2)/(len(x)-2)
    return f"median {np.median(abs(r)):.3f}, beyond 2 sigma {np.sum(abs(r)>2)}/{len(r)} at {[(round(float(w[i]),2),round(float(r[i]),2)) for i in np.flatnonzero(abs(r)>2)]}, slope {c[0]:+.0f} ({abs(c[0])/np.sqrt(cv[0,0]*c2):.1f}), ratio {np.median(s/e):.2f}, bin 13 {r[13]:+.2f}"
print("production:",bar(pr[:,0],pr[:,1]))
z=np.load(W+"b16_prod.npz"); base=z["0"][13]
for lab,i in (("352 in, flagged pixel dropped","1"),("352 in, pixel interpolated","3")):
    d=pr.copy(); d[13]=(pr[13,0]+z[i][13,0]-base[0], pr[13,1]*z[i][13,1]/base[1]); print(lab,"%.0f+-%.0f:"%tuple(d[13]),bar(d[:,0],d[:,1]))
x=L["x"]; n=np.array([((L["wave"]>=a)&(L["wave"]<b)&(x!=352)).sum() for a,b in E]); print("rows per bin",n)
F=np.interp(n,[1,2,3,4,6],[2.29,1.88,1.74,1.80,1.72]); FP=np.interp(n+(np.arange(34)==13),[1,2,3,4,6],[2.29,1.88,1.74,1.80,1.72])
print("errors x fake-transit factor, ours and theirs:",bar(pr[:,0],pr[:,1]*F,e*FP)); print("ours only x factor:",bar(pr[:,0],pr[:,1]*F))
g=np.hypot(pr[:,1]*F,e*FP); 
for i in (0,13,18): print("bin %.2f um factor %.2f our error %.0f -> %.0f"%(w[i],F[i],pr[i,1],pr[i,1]*F[i]))
