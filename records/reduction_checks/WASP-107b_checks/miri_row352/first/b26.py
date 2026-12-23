"""Does any Stage 1 choice lower the row-to-row scatter (rows 331-374, 352 out)? Real transit and fake dips at +-0.4 T, scatter in ppm about a 9-row smooth."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from px import *; from scipy.signal import savgol_filter
L=load("WASP-107b"); w=dict(zip(L["x"].astype(int),L["wave"])); t=L["t"]; D0=.0205; ref=None
for v in sys.argv[1:]:
    if len(glob.glob(W+f"rate/w107_seg*_{v}.npz"))<10: continue
    r,dq,r0=rates(v); 
    if v=="prod": r,dq=r[:,330-r0:376-r0],dq[:,330-r0:376-r0]
    f,_=rowflux(r,dq,330,L,method="optimal"); f[:,22]=.5*(f[:,21]+f[:,23]); s=f"{v:8s}"
    for sh in (0,-.4*.114,.4*.114):
        o=[]
        for i in range(1,45):
            if sh: q=shape(L,w[330+i],t,D0,shift=sh)[0]; d=fit(L,w[330+i],f[:,i],extra=[q],full=True,r1grid=np.geomspace(5,100,9)); o.append((-d[2]["b"][-2 if L["ramp"] else -1]*1e6,d[1]))
            else: o.append(fit(L,w[330+i],f[:,i]))
        o=np.array(o)[:,0]; h=(o-savgol_filter(o,9,2))[3:-3]; h=h[np.arange(4,42)!=22]; s+=f"  shift {sh*24:+.1f} h: {h.std():.0f}"
        if sh==0: ref=h if ref is None else ref; s+=f" (corr with prod {np.corrcoef(h,ref)[0,1]:.2f})"
    print(s,flush=True)
