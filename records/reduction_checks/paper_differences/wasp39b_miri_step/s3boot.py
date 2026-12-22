"""Stage 3 spectra (survey reduction): the drop past 10 um with a block bootstrap, and the chance of a step this large at ANY row between 9 and 11.4 um from noise about a straight line."""
import sys; sys.path[:0]=["/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight","/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/baseline_miri/mismatch_trace/item1"]
import numpy as np,h5py,json,pandas as pd
from mirilib import fit
from lcfit5 import s3file,VISITS
def run(key,cut=6):
    with h5py.File(s3file(key),"r") as f: x=f["x"][:].astype(int); w=f["wave_1d"][:].astype(float); t=f["time"][:].astype(float); D={"box":np.where(f["optmask"][:].astype(bool),np.nan,f["stdspec"][:].astype(float)),"optimal":f["optspec"][:].astype(float)}
    d=json.load(open(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/{VISITS[key]['target']}/orbit.json"))["detectors"]["mirimage"]; o=dict(t0=d["t0_bmjd"],per=VISITS[key]["period"],a=d["a_rs"],inc=d["inc"])
    n=len(t)-cut; rng=np.random.default_rng(3)
    for nm,s in D.items():
        s=pd.DataFrame(s).interpolate(limit_direction="both").to_numpy()
        def dep(m):
            y=s[:,m].sum(1); r=y-pd.Series(y).rolling(21,center=True,min_periods=5).median().to_numpy(); b=abs(r)>5*1.4826*np.nanmedian(abs(r)); q=fit(t[cut:],y[cut:],np.full(n,np.median(y)*1e-2),b[cut:],o,(.08,.10)); return q[0]*1e6,q[1]*(q[2]-q[2].mean())*1e6
        edges=np.arange(5,12.01,.25); c=(edges[1:]+edges[:-1])/2; q=[dep((w>=a)&(w<b)) for a,b in zip(edges[:-1],edges[1:])]; v=np.array([z[0] for z in q]); I=np.array([z[1] for z in q])
        for L in (20,60):
            B=np.array([sum(I[:,a:a+L].sum(1) for a in rng.integers(0,n-L+1,n//L)) for _ in range(3000)]); e=B.std(0); C=np.cov(B.T)
            def con(a,b):
                g=((c>=a[0])&(c<a[1]))/e**2; h=((c>=b[0])&(c<b[1]))/e**2; k=g/g.sum()-h/h.sum(); return k@v,np.sqrt(k@C@k)
            out=["%s: %+.0f +- %.0f"%((l,)+con(a,b)) for l,a,b in (("10-10.5 minus 9-10",(10,10.5),(9,10)),("10-11 minus 9-10",(10,11),(9,10)),("11-12 minus 9-10",(11,12),(9,10)))]
            m=(c>7.5); X=c[m]-10; Ci=np.linalg.inv(C[np.ix_(m,m)])
            def best(y):
                A0=np.column_stack([np.ones(m.sum()),X]); f0=y-A0@np.linalg.solve(A0.T@Ci@A0,A0.T@Ci@y); c0=f0@Ci@f0; r=[]
                for ed in np.arange(9,11.3,.25): A=np.column_stack([A0,X+10>ed]); g=y-A@np.linalg.solve(A.T@Ci@A,A.T@Ci@y); r.append(c0-g@Ci@g)
                return max(r),np.arange(9,11.3,.25)[int(np.argmax(r))],c0
            b0=best(v[m]); nul=np.array([best(z)[0] for z in B[:1000][:,m]]); print(key,nm,"block",L," ".join(out),"| best edge %.2f um, dchi2 %.1f (line chi2 %.1f/%d), chance of that anywhere %.3f"%(b0[1],b0[0],b0[2],m.sum()-2,(nul>=b0[0]).mean()),flush=True)
for k in ("W39","W80","H12","W107"): run(k)
