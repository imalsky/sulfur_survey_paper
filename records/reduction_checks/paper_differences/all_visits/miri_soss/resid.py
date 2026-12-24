import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, miri as M, numpy as np, pandas as pd
rows=[]
def report(name,g):
    w,dp,ep,do,eo,r=g["_plot"]; r=np.asarray(r)
    order=np.argsort(-np.abs(r))[:3]
    thirds=np.array_split(np.arange(len(w)),3)
    th=[1e6*np.mean(do[i]-dp[i]) for i in thirds]  # offset-removed diff, by wavelength third (ppm)
    # runs of same sign |r|>1
    runs=[];i=0
    s=np.sign(r)
    while i<len(r):
        j=i
        while j+1<len(r) and s[j+1]==s[i] and abs(r[j+1])>1: j+=1
        if abs(r[i])>1 and j-i>=2: runs.append("%.2f-%.2f um n=%d r~%+.1f"%(w[i],w[j],j-i+1,np.mean(r[i:j+1])))
        i=j+1
    print("%-24s off %+6.1f n %3d  max|r| %s | thirds(ppm, off-removed) %s | runs %s | corr(res_neighbors) %.2f"%(name,g["offset_ppm"],len(w),", ".join("%.3f um %+.1f"%(w[k],r[k]) for k in order),["%+.0f"%x for x in th],runs[:3],np.corrcoef(r[:-1],r[1:])[0,1]),flush=True)
    rows.append(dict(visit=name,n=len(w),offset=g["offset_ppm"],max_resid=";".join("%.3f:%+.1f"%(w[k],r[k]) for k in order),thirds_ppm=";".join("%+.0f"%x for x in th),runs=";".join(runs),lag1=np.corrcoef(r[:-1],r[1:])[0,1]))
for t,d in (("WASP-39b_SOSS","order1"),("WASP-39b_SOSS","order2"),("WASP-96b_SOSS","order1"),("WASP-96b_SOSS","order2"),("WASP-107b_SOSS","order1"),("WASP-107b_SOSS","order2"),("WASP-166b_SOSS","order1"),("TOI-1130b_SOSS","order1"),("HAT-P-12b_SOSS","order1"),("HAT-P-12b_SOSS","order2")):
    V=L.setup(t,d); report(t+" "+d,L.bar(V,L.fit(V)))
for t in ("WASP-39b_MIRI_LRS","WASP-80b_MIRI_LRS","WASP-107b_MIRI_LRS","HD209458b_MIRI_LRS","HAT-P-12b_MIRI_LRS"):
    V=M.load(t); report(t,M.bar_from(V,V["fits"]["rp"].to_numpy()))
pd.DataFrame(rows).to_csv("out/residuals.csv",index=False)
