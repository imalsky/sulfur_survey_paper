"""Every variant's bin depths (least squares, survey fit) against the four published columns: slope, and the two odd bins; plus the red/blue share of the custom linearity effect present in each published column."""
import sys,io,contextlib; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri")
b=io.StringIO()
with contextlib.redirect_stdout(b):
    import pairs as Q
import numpy as np
S,x,e=Q.S,Q.x,Q.e; row=np.array([0]); red=x>8.0
A=S["dyrek_s13b"][0]; L=np.load("lin305_depth.npy") if False else None
for p in Q.pub:
    d,s=S[p]; c=S["rscd4"][0]; g=S["dyrek_s1"][0]-c
    for nm,m in (("blue of 8",x<8),("red of 8",x>=8)):
        w=1/(s[m]**2+S["dyrek_s1"][1][m]**2); y=d[m]-c[m]; f=(w*g[m]*y).sum()/(w*g[m]**2).sum(); print("%-9s %-9s share of the custom-file effect: %+.2f +- %.2f (no offset freedom)  mean effect %+.0f ppm"%(p,nm,f,(w*g[m]**2).sum()**-.5,g[m].mean()))
