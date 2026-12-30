"""WASP-39b MIRI: exact marginal posterior of the depth on the record's own light curves with the record's stated model and priors
(epf: rp, u1, u2 (Kipping), c0, c1, r0, r1 U(5,100), ypos, ywidth, scatter free). Linear terms integrated analytically, r1, u1, u2, rp on grids: no chain."""
import h5py, numpy as np, glob, sys, xarray as xr, os
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss"); from bootlib import transit
from multiprocessing import Pool
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"; B=P+"records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/"
o=dict(t0=59791.1120684+49*4.0552842,per=4.0552842,a=11.39,inc=87.7369); ld=np.loadtxt(B+"Eureka!_ECF_files/WASP39b_KippingLD_spectra.txt")
with h5py.File(B+"Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves/Eureka!_reduction-spectroscopic-light-curves.h5") as h:
    t=h["time"][()]-2400000.5; F=np.array([h[f"f_{i:04d}"][()] for i in range(28)]); E=np.array([h[f"fe_{i:04d}"][()] for i in range(28)]); Mo=np.array([h[f"model_{i:04d}"][()] for i in range(28)])
with h5py.File(B+"Figure2_Spectra/spectra/Eureka!-wasp-39b-spectrum.h5") as h: pub,epub,w=h["dppm"][()],h["dppm_error"][()],h["wavelength"][()]
s3=glob.glob(P+"data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]; d=xr.open_dataset(s3); tt=d.time.values; tt=tt-2400000.5 if tt[0]>2e6 else tt
k=np.abs(tt[None]-t[:,None]).argmin(1); y=d.centroid_y.values[k]; s=d.centroid_sy.values[k]; y=y-np.nanmean(y); s=s-np.nanmean(s); assert np.abs(tt[k]-t).max()<2e-5
RP=np.linspace(.08,.19,111); R1=np.r_[np.arange(5,30,1.),np.arange(30,101,5.)]; WR=np.gradient(R1); GU=[(a,b) for a in (-.2,-.1,0,.1,.2) for b in (-.2,-.1,0,.1,.2)]
def one(a):
    i,yp,free=a; s0=epub[i]/2/pub[i]**.5*1e-3; RP=pub[i]**.5*1e-3+s0*np.linspace(-7,7,71); g=np.isfinite(F[i])&np.isfinite(E[i]); f=F[i][g]/np.median(F[i][g]); e=E[i][g]/np.median(F[i][g]); T=t[g]; tm=T-T.mean(); ts=T-t[0]; w0=1/e**2; n=g.sum()
    # the record's errors already carry scatter_mult: chi2/N=1 for its own model
    lp=np.full((len(RP),len(R1)),-np.inf); chi=lp.copy()
    for (da,db) in (GU if free else [(0,0)]):
        u=[ld[i,0]+da,ld[i,1]+db]
        if min(u)<0 or max(u)>1: continue
        q=2*np.sqrt(u[0])*u[1],np.sqrt(u[0])*(1-2*u[1]); pr=-.5*((da/.1)**2+(db/.1)**2)
        for a_,rp in enumerate(RP):
            Tr=transit(T,o,q,rp)
            for b_,r1 in enumerate(R1):
                c=[Tr,Tr*tm,Tr*np.exp(-r1*ts)]+([Tr*y[g],Tr*s[g]] if yp else []); A=np.array(c).T; ps=np.array([.01,.01,.1]+([.1,10] if yp else [])); m0=np.array([1.001,0,0]+([0,0] if yp else []))
                N=(A*w0[:,None]).T@A+np.diag(ps**-2); b=(A*w0[:,None]).T@f+m0/ps**2; x=np.linalg.solve(N,b); q2=(w0*f*f).sum()+(m0**2/ps**2).sum()-b@x
                v=-.5*q2-.5*np.linalg.slogdet(N)[1]+pr-.5*((rp-.148)/.05)**2+np.log(WR[b_]); lp[a_,b_]=np.logaddexp(lp[a_,b_],v)
    p=np.exp(lp-lp.max()); m=p.sum(1); c=np.cumsum(m)/m.sum(); D=RP**2*1e6; md,lo,hi=(np.interp(z,c-.5*m/m.sum(),D) for z in (.5,.16,.84)); r=p.sum(0); r/=r.sum(); cr=np.cumsum(r)
    ip=np.unravel_index(np.argmax(lp),lp.shape); return i,md,lo,hi,D[ip[0]],R1[np.searchsorted(cr,.5)],r[R1<10].sum()
if __name__=="__main__":
    for lab,yp,free in (("record model: ramp, line, ypos, ywidth, free LD",True,True),("no trace terms, free LD",False,True)):
        with Pool(4) as p: q=np.array(sorted(p.map(one,[(i,yp,free) for i in range(28)],chunksize=1)))
        print("==",lab); print(" wave  published  post.median  16  84  mode  r1 median  P(r1<10)")
        for j in range(28): print(f"{w[j]:6.3f} {pub[j]:8.0f}+-{epub[j]:5.0f} {q[j,1]:8.0f} {q[j,2]:7.0f} {q[j,3]:7.0f} {q[j,4]:7.0f} {q[j,5]:5.0f} {q[j,6]:.2f}")
        for nm,m in (("5-10",w<10),(">10",w>10)):
            z=q[m,1]-pub[m]; print(f"{nm}: median-pub mean {z.mean():+.1f}, sd {z.std(ddof=1):.0f}, sd/sqrt(n) {z.std(ddof=1)/m.sum()**.5:.0f}; weighted by published errors {np.average(z,weights=epub[m]**-2):+.1f}; mode-pub {(q[m,4]-pub[m]).mean():+.1f}; half width/pub error {np.median((q[m,3]-q[m,2])/2/epub[m]):.2f}",flush=True)
