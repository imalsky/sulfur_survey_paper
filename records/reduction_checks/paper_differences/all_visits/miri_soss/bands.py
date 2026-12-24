import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, numpy as np
for t,d,edges in (("WASP-96b_SOSS","order1",[0.6,0.85,1.0,1.27,1.5,1.75,2.0,2.1,2.4,2.9]),("WASP-107b_SOSS","order1",[0.6,0.85,1.0,1.27,1.5,1.75,2.0,2.4,2.9]),("WASP-39b_SOSS","order1",[0.6,0.85,1.0,1.27,1.5,1.75,2.0,2.4,2.9])):
    V=L.setup(t,d); g=L.bar(V,L.fit(V)); w,dp,ep,do,eo,r=g["_plot"]; diff=1e6*(do-dp); sig=1e6*np.hypot(eo,ep)
    out=[]
    for a,b in zip(edges[:-1],edges[1:]):
        m=(w>=a)&(w<b)
        if m.sum(): out.append("%.2f-%.2f: %+.0f (n%d, se %.0f)"%(a,b,np.average(diff[m],weights=1/sig[m]**2),m.sum(),1/np.sqrt(np.sum(1/sig[m]**2))))
    print(t,d,"off %.1f"%g["offset_ppm"],"| offset-removed mean diff by band:",*out,sep="\n   ")
    if t.startswith("WASP-96"):
        k=np.argsort(-np.abs(r))[:3]; print("  worst bins",[(round(w[i],4),round(r[i],2),round(diff[i],0),round(sig[i],0)) for i in k]); 
        print("  bins near 2.05:",[(round(w[i],4),round(r[i],2)) for i in np.flatnonzero((w>2.02)&(w<2.07))])
