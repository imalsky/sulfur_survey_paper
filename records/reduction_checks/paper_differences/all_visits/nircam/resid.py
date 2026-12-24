"""Residual structure of every visit against its published spectrum: after the constant offset, per-quarter means, the largest bins, the longest same-sign run,
and the best single step (two-level) against the straight line."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
VIS=["WASP-80b_F322W2","WASP-80b_F444W","GJ3470b_F322W2","GJ3470b_F444W","WASP-107b_F322W2","WASP-107b_F444W","HD209458b_F322W2","HD209458b_F444W","WASP-39b_F322W2"]
rows=[]
for v in VIS:
    s=C.load_settings(v,"nrcalong"); top=L.topdir(v); lc=L.load(top); k=L.driver_kept(s,top,lc["t"])
    f=L.fit_all(s,lc,L.orbit_of(json.load(open(f"{top}/orbit.json"))),s["period"],kept=k.copy()); g=L.bar(f,s)
    wave,d_pub,e_pub,d_ours,e_ours,resid=g["_plot"]; diff=(d_ours-d_pub)*1e6; sig=np.hypot(e_ours,e_pub)*1e6
    q=np.array_split(np.arange(len(wave)),4); qm=[diff[i].mean() for i in q]
    sgn=np.sign(diff); run=1;best=1
    for i in range(1,len(sgn)):
        run=run+1 if sgn[i]==sgn[i-1] else 1; best=max(best,run)
    top3=np.argsort(-np.abs(resid))[:3]
    # best step (two levels) vs line, weights 1/sig^2
    w=1/sig**2; x=wave-wave.mean(); chi_line=np.sum(w*(diff-np.polyval(np.polyfit(x,diff,1,w=1/sig),x))**2)
    bestc=(1e99,None)
    for j in range(3,len(wave)-3):
        a=np.average(diff[:j],weights=w[:j]); b=np.average(diff[j:],weights=w[j:]); c=np.sum(w[:j]*(diff[:j]-a)**2)+np.sum(w[j:]*(diff[j:]-b)**2)
        if c<bestc[0]: bestc=(c,(wave[j-1:j+1].mean(),b-a))
    print(f"{v:18s} n{len(wave):4d} offset {g['offset_ppm']:+7.1f} | quarter means after offset (ppm, blue->red) {np.round(qm,1)} | longest same-sign run {best} | top |resid| bins (um:sigma) {[(round(float(wave[i]),3),round(float(resid[i]),2)) for i in top3]} | best step at {bestc[1][0]:.3f} um of {bestc[1][1]:+.1f} ppm: chi2 {bestc[0]:.1f} vs line {chi_line:.1f}")
