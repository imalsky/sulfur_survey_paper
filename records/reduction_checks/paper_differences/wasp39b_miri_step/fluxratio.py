"""Out-of-transit star spectrum of WASP-39 across row 242 against four other visits: how much extra star-shaped light could switch on at 10.0 um?
Per row: ln(F39/Fother), line fitted to rows 222-262 plus a step at row 242 (redder rows are smaller). The other stars are the same instrument, so its throughput cancels."""
import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1")
import h5py,numpy as np
from lcfit5 import s3file,VISITS
D={}
for k in VISITS:
    with h5py.File(s3file(k),"r") as f: x=f["x"][:]; s=f["stdspec"][:].astype(float); m=f["optmask"][:].astype(bool)
    s[m]=np.nan; n=len(s); a=np.nanmedian(s[-n//5:],0); D[k]=dict(zip(x.astype(int),a)); D[k+"_e"]=dict(zip(x.astype(int),1.4826*np.nanmedian(abs(s[-n//5:]-a),0)/a/(n//5)**.5))
def step(num,den,r0,hw=20,deg=1):
    r=np.arange(r0-hw,r0+hw); y=np.log([D[num][i]/D[den][i] for i in r]); u=(r-r0)/hw; A=np.column_stack([u**j for j in range(deg+1)]+[(r<r0)*1.]); c,*_=np.linalg.lstsq(A,y,rcond=None); q=y-A@c; q=q-0; s=1.4826*np.median(abs(q-np.median(q))); ok=abs(q)<4*s; c,*_=np.linalg.lstsq(A[ok],y[ok],rcond=None); q=(y-A@c)[ok]; e=np.sqrt(q@q/(ok.sum()-A.shape[1])*np.linalg.inv(A[ok].T@A[ok])[-1,-1]); return c[-1]*100,e*100
print("step at row 242 (redder minus bluer), % of flux; dilution needed for the depth step: +4 to +4.7 %")
for deg in (1,2):
    for o in ("H12","W80","H209","W107"): print("deg",deg,"W39/%s: %+.2f +- %.2f %%"%((o,)+step("W39",o,242,deg=deg)),"| same at rows 262,232,222:",["%+.2f+-%.2f"%step("W39",o,r,deg=deg) for r in (262,232,222)])
print("\ngradual version: ln ratio fitted with a line in wavelength over 6.5-9.75 um, excess past 10 um against its extrapolation (scatter of 9 five-row groups gives the error)")
with h5py.File(s3file("W39"),"r") as f: X=f["x"][:].astype(int); W=f["wave_1d"][:].astype(float)
wl=dict(zip(X,W))
for o in ("H12","W80","H209","W107"):
    r=np.array([i for i in X if 6.5<=wl[i]<=12 and i in D[o]]); l=np.array([wl[i] for i in r]); y=np.log([D["W39"][i]/D[o][i] for i in r]); g=np.isfinite(y); r,l,y=r[g],l[g],y[g]; b=l<9.75
    p,c=np.polyfit(l[b],y[b],1,cov=True); q=y-np.polyval(p,l); out=[]
    for lo,hi in ((9.0,9.75),(10,10.5),(10.5,11),(11,11.8)):
        m=(l>=lo)&(l<hi); xm=l[m].mean(); e=np.hypot(1.25*q[m].std()/m.sum()**.5,np.sqrt(c[0,0]*xm**2+2*c[0,1]*xm+c[1,1])); out.append("%s-%s: %+.2f+-%.2f %%"%(lo,hi,100*np.median(q[m]),100*e))
    print("W39/"+o,"  ".join(out))
