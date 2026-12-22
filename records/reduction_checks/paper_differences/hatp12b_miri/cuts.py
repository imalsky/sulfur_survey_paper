"""Point estimates only: is the match at the frozen setting stable against the cut?"""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hatp12b")
import numpy as np, engine as E, lcs, run_tests as R
from multiprocessing import Pool
wv=lcs.pinned_bins()[:25].mean(1); c,ec=E.cascade_pub(); c,ec=c[:25]*1e6,ec[:25]*1e6; ep=E.production_pub()[1]*1e6; w=1/(ec**2+ep**2); w/=w.sum(); x=wv-(w*wv).sum()
tm=dict(lam=(1e-3,1e6,180),regularize_dc=True); J=[(k,e,cut,o) for e in ("stdspec","optspec") for k in ("cpm","param") for o in (1,2) for cut in (40,75,120,150,195)]
def f(j): k,e,cut,o=j; d,_=R.fit_variant("x",(k,e,cut,dict(tm,torder=o) if k=="cpm" else dict(torder=o)),np.arange(R.NT)); r=d*1e6-c; m=(w*r).sum(); return j,(w*x*(r-m)).sum()/(w*x*x).sum(),m,(((r-m)/ec)**2).sum()
if __name__=="__main__":
    with Pool(3) as p:
        for j,s,m,q in p.map(f,J): print("%-6s %-8s cut %3d order %d: slope %+5.0f mean %+5.0f chi2 %6.1f/24"%(j+(s,m,q)) if False else "%-6s %-8s cut %3d order %d: slope %+5.0f mean %+5.0f chi2 %6.1f/24"%(j[0],j[1],j[2],j[3],s,m,q))
