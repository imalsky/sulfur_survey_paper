import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, numpy as np
for det in ("order1","order2"):
    V=L.setup("WASP-96b_SOSS",det); h=V["held"]
    print(det,"base",L.summ(L.bar(V,L.fit2(V)[0])), "our a %.4f inc %.4f b %.4f"%(h["a"],h["inc"],h["a"]*np.cos(np.radians(h["inc"]))))
    for a,inc,name in ((8.9890,85.343,"Radica a, i=85.343"),(8.9890,np.degrees(np.arccos(0.7295/8.989)),"Radica a, b=.7295")):
        ob=dict(h,a=a,inc=float(inc)); print("  %-22s"%name,"b=%.4f"%(a*np.cos(np.radians(inc))),L.summ(L.bar(V,L.fit2(V,orbit=ob)[0])))
    ob=dict(h,a=8.9890,inc=85.343)
    print("  Radica orbit, no slope",L.summ(L.bar(V,L.fit2(V,orbit=ob,slope=True)[0])))
