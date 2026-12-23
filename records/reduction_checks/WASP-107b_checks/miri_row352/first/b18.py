"""Placebo: at every other place in 222-391, what does leaving one row out of a three-row bin do? And how odd is row 352's depth?
Row 352's own flagged-pixel state is copied: the row left out is measured without its brightest pixel."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from px import *; from scipy.signal import savgol_filter
L=load("WASP-107b"); r,dq,r0=rates("prod"); w=dict(zip(L["x"].astype(int),L["wave"]))
f,R=rowflux(r,dq,r0,L,method="optimal"); b=r-np.nanmean(np.where(((COL>=11)&(COL<25))|((COL>=48)&(COL<60)),np.where((dq&1).mean(0)>.5,np.nan,r),np.nan),2)[:,:,None]
# optimal row flux without the centre pixel (col 36): mark it static-bad in a copy
dq2=dq.copy(); dq2[:,:,36-4]|=1; g,_=rowflux(r,dq2,r0,L,method="optimal")
ch=[];lo=[];mid=[]; rows=np.arange(222,392); full=np.array([fit(L,w[a],f[:,a-r0]) for a in rows]); noc=np.array([fit(L,w[a],g[:,a-r0]) for a in rows])
hp=lambda d: d-savgol_filter(np.where(rows==352,.5*(np.roll(d,1)+np.roll(d,-1)),d),15,2)
i=int(np.flatnonzero(rows==352)[0]); a=hp(full[:,0]); c=noc[:,0]-savgol_filter(np.where(rows==352,.5*(np.roll(full[:,0],1)+np.roll(full[:,0],-1)),full[:,0]),15,2); k=(rows!=352)&(rows>=230)&(rows<388)
for lab,sel in(("all rows 230-387",k),("rows 300-387",k&(rows>=300))):
    print(lab,f"row depth about the smooth spectrum: sd {np.std(a[sel]):.0f}; same without the centre pixel: mean {np.mean(c[sel]):+.0f} sd {np.std(c[sel]):.0f}; row 352 (no centre pixel) {c[i]:+.0f} = {(c[i]-np.mean(c[sel]))/np.std(c[sel]):+.2f} sd; rows at least as far {np.mean(abs(c[sel]-c[sel].mean())>=abs(c[i]-c[sel].mean())):.3f}")
def three(a): 
    F=f[:,[a-r0,a+1-r0]].sum(1); return fit(L,w[a+1],F)[0],fit(L,w[a+1],F+g[:,a+2-r0])[0]
o={}
for a in range(230,388):
    if 352 in(a,a+1,a+2) and a!=350: continue
    o[a]=three(a)
A=np.array([[a,*o[a]] for a in o]); d=A[:,1]-A[:,2]; s=A[:,0]!=350; h=s&(A[:,0]>=300); x=d[A[:,0]==350][0]
print(f"two rows minus three rows: here {x:+.0f} ppm; elsewhere mean {d[s].mean():+.0f} sd {d[s].std():.0f}; share with |change| >= this {np.mean(abs(d[s])>=abs(x)):.3f}; rows>=300: sd {d[h].std():.0f}, share {np.mean(abs(d[h])>=abs(x)):.3f}")
np.savez(W+"b18.npz",rows=rows,full=full,noc=noc,A=A)
