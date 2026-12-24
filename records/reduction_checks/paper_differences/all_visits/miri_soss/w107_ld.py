import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/miri_soss")
import miri as M, numpy as np
M.LDLO,M.LDHI=0.0,1.0
V=M.load("WASP-107b_MIRI_LRS"); h=V["held"]; ctrl=M.run(V)
dy=dict(t0=59963.9687968,per=5.7214742,a=18.10815,inc=89.59059)
def fl(name,**kw):
    v=M.run(V,**kw)
    # u at bound: refit to get u? use free_ld results via re-run of fit_ch returning x; approximate by LD columns not returned -> recompute quickly
    g=M.variant_bar(V,ctrl,v); print(" %-28s"%name,M.summ(g),flush=True)
fl("Dyrek orbit",orbit=dy)
fl("free LD [0,1]",free_ld=True)
fl("orbit + free LD [0,1]",orbit=dy,free_ld=True)
fl("orbit + free LD [0,1] + c2",orbit=dy,free_ld=True,quad=True)
fl("c2",quad=True)
