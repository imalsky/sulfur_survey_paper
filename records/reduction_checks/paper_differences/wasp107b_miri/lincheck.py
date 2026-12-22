"""Do WASP-107b's own mean ramps come out straight under the default 0032 file and under the released custom file, row by row?
Curvature = last-third minus first-third pair difference, in % of the mean pair difference, groups 5 to end-1, column 36 and wings; error from 6 blocks of integrations."""
import numpy as np, glob
from astropy.io import fits
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-107b_MIRI_LRS/uncal/"
import sys; cus,dfl=sys.argv[1:3]
with fits.open(sorted(glob.glob(P+"*seg009*uncal.fits"))[0],memmap=False) as h:
    D=h["SCI"].data; n=D.shape[0]; ng=h["SCI"].header["NAXIS3"]; B=[np.asarray(D[a:a+80],float).mean(0) for a in np.linspace(0,n-80,6).astype(int)]
print("groups",ng,"integrations in file",n)
C={k:fits.getdata(f,1)[:,528:944,:72].astype(float) for k,f in (("default",dfl),("custom",cus))}
ZERO=len(sys.argv)>3
if ZERO: B=[b-b[0] for b in B]
print("signal used:","minus first group" if ZERO else "absolute DN","; first group DN at 385,36:",B[0][0][385,36],"; end",B[0][ng-2][385,36])
def lin(r,c): return sum(c[i][None]*r**i for i in range(c.shape[0]))
G=np.arange(5,ng-1)
def curv(r):
    d=np.diff(r[G],axis=0); k=len(d)//3; return 100*(d[-k:].mean(0)-d[:k].mean(0))/d.mean(0)
print("%4s %4s %9s"%("row","col","DN end")+"".join("%18s"%s for s in ("raw","default","custom")))
for cols in ((36,),(35,37),(34,38)):
    for r0 in (390,380,360,340,320,308,300,290,280,260,240,220,200,180,165):
        s=slice(r0-4,r0+5); o=[]
        for k in (None,"default","custom"):
            v=np.array([np.mean([curv(b if k is None else lin(b,C[k]))[s][:,list(cols)].mean()]) for b in B]); o.append("%+9.2f+-%4.2f"%(v.mean(),v.std(ddof=1)/6**.5))
        print("%4d %4s %9.0f"%(r0,cols[0],B[0][ng-2][s][:,list(cols)].mean())+"".join("%18s"%x for x in o))
