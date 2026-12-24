import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import lib2 as L, numpy as np
AU_RS=215.03215567
def inc_b(a,b): return float(np.degrees(np.arccos(b/a)))
def run(t,det,cases,label=""):
    V=L.setup(t,det); print("==",t,det,"base",L.summ(L.bar(V,L.fit2(V)[0])))
    for name,kw in cases(V).items():
        df,us=L.fit2(V,**kw); g=L.bar(V,df); extra=""
        if isinstance(kw.get("ld"),str): extra=" u at bound %d mean u %.3f %.3f"%(int(np.sum((us<=1e-4)|(us>=1-1e-4))),us[:,0].mean(),us[:,1].mean())
        print("  %-26s"%name,L.summ(g)+extra,flush=True)
def orb(V,t0,a,inc,per=None): return dict(t0=t0,per=V["held"]["per"] if per is None else per,a=a,inc=inc)
# WASP-107b
for d,b,t0 in (("order1",0.1191,2460107.50587072),("order2",0.1395,2460107.50585112)):
    a=0.0566*AU_RS/0.67
    def cases(V,a=a,b=b,t0=t0):
        ob=orb(V,t0-2400000.5,a,inc_b(a,b)); return {"paper orbit":dict(orbit=ob),"free LD":dict(ld="free"),"no slope":dict(slope=False),"orbit+freeLD":dict(orbit=ob,ld="free"),"freeLD+noslope":dict(ld="free",slope=False),"all paper":dict(orbit=ob,ld="free",slope=False)}
    run("WASP-107b_SOSS",d,cases)
# WASP-166b
def c166(V):
    ob=orb(V,60309.390933,11.07,87.78); return {"paper orbit":dict(orbit=ob),"free LD":dict(ld="free"),"orbit+freeLD":dict(orbit=ob,ld="free")}
run("WASP-166b_SOSS","order1",c166)
# HAT-P-12b
def c12(V):
    ob=orb(V,60115.447938,11.69,inc_b(11.69,0.258),per=3.21305751); return {"paper orbit":dict(orbit=ob),"free LD":dict(ld="free"),"no slope":dict(slope=False),"clip first":dict(clip=[(0,1)]),"orbit+clip+noslope":dict(orbit=ob,slope=False,clip=[(0,1)]),"orbit+freeLD+clip+noslope":dict(orbit=ob,ld="free",slope=False,clip=[(0,1)])}
for d in ("order1","order2"): run("HAT-P-12b_SOSS",d,c12)
