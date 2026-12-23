"""Are rows 351, 353 special? Leak from row 352 through Stage 3 (production minus an extraction with every row on its own), jump flags, profile, neighbour-column effect of the flagged pixel."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from px import *
L=load("WASP-107b"); r,dq,r0=rates("prod"); w=dict(zip(L["x"].astype(int),L["wave"])); ix={int(a):i for i,a in enumerate(L["x"])}
fo,R=rowflux(r,dq,r0,L,method="optimal"); fb,_=rowflux(r,dq,r0,L,method="box"); rows=np.arange(300,390); rows=rows[rows!=352]
d=np.array([[fit(L,w[a],f)[0] for f in (np.where(L["optmask"][:,ix[a]],np.nan,L["opt"][:,ix[a]]),L["std"][:,ix[a]],fo[:,a-r0],fb[:,a-r0])] for a in rows])
for lab,q in (("production optimal - own-row optimal",d[:,0]-d[:,2]),("production box - own-row box",d[:,1]-d[:,3]),("optimal - box (production)",d[:,0]-d[:,1])): print(f"{lab}: all rows {q.mean():+.0f} sd {q.std():.0f}; row 351 {q[rows==351][0]:+.0f}, 353 {q[rows==353][0]:+.0f}")
js=np.mean([np.load(W+f"rate/w107_seg{s:03d}_prod.npz")["jump"].mean(0) for s in range(1,11)],0)  # rows 330-375, cols 4-67
a=js[:,31-4:42-4].mean(1); print("jump flags per group, aperture mean (1e-4): rows 348-356",(a[18:27]*1e4).round(2),"all rows median %.2f sd %.2f"%(np.median(a)*1e4,a.std()*1e4)); print("  (352,36) and rows above/below",js[20:25,32]*1e4)
# the flagged pixel's neighbours: noise and depth of (351,36),(353,36) against other rows' col 36 in raw data
for v in ("WASP-107b","WASP-39b","HD209458b"):
    z=np.load(W+f"b11_{v}.npz"); D=z["D"][:92,4,0]; k=np.r_[0:51,54:92]; print(v,"col-36 depth of rows 351, 353 in sd of the column: %+.1f %+.1f"%tuple((D[[51,53]]-np.median(D[k]))/D[k].std()),"; relative depth of (352,36) %+.1f"%((D[52]-np.median(D[k]))/D[k].std()))
