"""The 6.75-7.00 um survey bin (rows 349-354) in the five visits: row 352 out (survey), in without its flagged pixel, in with it (raw ramps, three visits)."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *
col=np.arange(4,68); bg=((col>=11)&(col<25))|((col>=48)&(col<60)); ap=abs(col-36)<=5
for v in VISITS:
    L=load(v); x=L["x"]; w=L["wave"]; rows=[int(r) for r in x[(w>=6.75)&(w<7.0)]]; D0=np.median(L["prod"][:,0])*1e-6
    S=lambda rr: np.where(L["optmask"],np.nan,L["opt"])[:,[int(np.flatnonzero(x==r)[0]) for r in rr]].sum(1); o352=[r for r in rows if r!=352]
    a,b=fit(L,6.875,S(o352),D0=D0),fit(L,6.875,S(rows),D0=D0); s=f"{v:10s} rows {rows}: production, 352 out {a[0]:.0f}+-{a[1]:.0f}; in, pixel dropped {b[0]:.0f}+-{b[1]:.0f} ({b[0]-a[0]:+.0f})"
    fs=sorted(glob.glob(W+f"raw/{v}_seg*.npz"))
    if fs:
        r=np.concatenate([np.load(f)["ls"] for f in fs]).astype(float); r=r-r[:,:,bg].mean(2)[:,:,None]; T=lambda rr,A=ap: sum(r[:,q-300][:,A].sum(1) for q in rr); n36=ap&(col!=36)
        c,d,e=fit(L,6.875,T(o352),D0=D0),fit(L,6.875,T(rows),D0=D0),fit(L,6.875,T(o352)+T([352],n36),D0=D0); s+=f"; raw: out {c[0]:.0f}+-{c[1]:.0f}, in with the pixel {d[0]:.0f}+-{d[1]:.0f} ({d[0]-c[0]:+.0f}), in without it ({e[0]-c[0]:+.0f})"
    print(s,flush=True)
