import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, json, numpy as np
for det in ("order1","order2"):
    V=L.setup("WASP-39b_SOSS",det); O=L.setup("WASP-39b_SOSS",det,root="superseded_20261223_182224")
    print(det,"old LC n",O["t"].size,"new",V["t"].size, "old kept",O["kept"].sum(),"new kept",V["kept"].sum(),"orbits old",O["held"],"new",V["held"])
    print(" old bins == new bins:", O["edges"].shape==V["edges"].shape and np.allclose(O["edges"],V["edges"]))
    print(" old data old orbit/LD  ",L.summ(L.bar(O,L.fit(O))))
    print(" old data NEW orbit     ",L.summ(L.bar(O,L.fit(O,orbit=V["held"]))))
    print(" new data OLD orbit     ",L.summ(L.bar(V,L.fit(V,orbit=O["held"]))))
    print(" new data new orbit     ",L.summ(L.bar(V,L.fit(V))))
    print(" LD new - old median u1,u2:",np.median(V["ld"][:,0]-O["ld"][:,0]),np.median(V["ld"][:,1]-O["ld"][:,1]))
    print(" new data NEW orbit OLD LD",L.summ(L.bar(V,L.fit(V,ld=O["ld"]))))
