import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, numpy as np
for det in ("order1","order2"):
    V=L.setup("HAT-P-12b_SOSS",det)
    rem=np.flatnonzero(np.logical_not(V["kept"])); print(det,"removed integrations",rem.tolist(), V["s"]["removed_integrations"], V["s"]["start_trim_s"])
    ob=dict(t0=60115.447938,per=3.21305751,a=11.69,inc=float(np.degrees(np.arccos(0.258/11.69))))
    print(" base",L.summ(L.bar(V,L.fit2(V)[0])))
    W=dict(V); W["kept"]=np.ones_like(V["kept"])
    print(" keep all integrations",L.summ(L.bar(W,L.fit2(W)[0])))
    print(" paper orbit, keep all",L.summ(L.bar(W,L.fit2(W,orbit=ob)[0])))
    print(" paper orbit, keep all, no slope",L.summ(L.bar(W,L.fit2(W,orbit=ob,slope=False)[0])))
    print(" paper orbit, keep all, drop first int, no slope",L.summ(L.bar(W,L.fit2(W,orbit=ob,slope=False,clip=[(0,1)])[0])))
