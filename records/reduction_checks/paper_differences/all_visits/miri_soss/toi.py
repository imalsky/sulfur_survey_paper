import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, numpy as np, json
V=L.setup("TOI-1130b_SOSS","order1"); h=V["held"]; a=h["a"]
print("base",L.summ(L.bar(V,L.fit2(V)[0])),"a %.4f inc %.4f b %.4f"%(a,h["inc"],a*np.cos(np.radians(h["inc"]))))
o=json.load(open(V["top"]/"orbit.json"))
print("set_by",{k:(round(x["a_rs"],3),round(x["b"],4),round(x["b_err"],4)) for k,x in o["planet_orbit"]["set_by"].items()}, "planet a %.3f+-%.3f b %.4f+-%.4f"%(o["planet_orbit"]["a_rs"],o["planet_orbit"]["a_err"],o["planet_orbit"]["b"],o["planet_orbit"]["b_err"]))
for b in (0.50,0.515,0.53,0.548,0.57,0.60):
    ob=dict(h,inc=float(np.degrees(np.arccos(b/a)))); g=L.bar(V,L.fit2(V,orbit=ob)[0]); print(" b=%.3f"%b,L.summ(g))
# error ratio anatomy: scatter_mult and raw ratio
df,_=L.fit2(V); g=L.bar(V,df); print("median scatter_mult of pub-bin fits",g["median_scatter_mult"])
