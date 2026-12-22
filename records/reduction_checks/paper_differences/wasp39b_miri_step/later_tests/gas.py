"""Can an absorber make it? Depth(5-11.75 um) = offset + H ln(exp(m/H) + A k(lambda)), m = Powell's best fit with SO2 (or with free SO2), H = 390 ppm; every gas k-table and four condensates at 3 radii. Full bootstrap covariance."""
import numpy as np,h5py,glob
from scipy.optimize import minimize_scalar,nnls
P="/home/imalsky/VULCAN_Project/"; z=np.load("planet_full.npz"); x,d,C=z["x"],z["dep"],np.cov(z["bt"].T); hw=np.diff(x).mean()/2; Ci=np.linalg.inv(C); H=390.
A=z["model"]; m=np.array([A[(A[:,0]>=a-hw)&(A[:,0]<a+hw),1].mean() if ((A[:,0]>=a-hw)&(A[:,0]<a+hw)).any() else np.interp(a,A[:,0],A[:,1]) for a in x])*1e4; mn=np.array([A[(A[:,0]>=a-hw)&(A[:,0]<a+hw),3].mean() if ((A[:,0]>=a-hw)&(A[:,0]<a+hw)).any() else np.interp(a,A[:,0],A[:,3]) for a in x])*1e4
T={}
for f in sorted(glob.glob(P+"vulcan-retrieval/data/exomolop/*.ktable.h5")):
    with h5py.File(f) as h:
        nu=h["bin_centers"][()]; k=h["kcoeff"]; p=h["p"][()]; t=h["t"][()]; w=h["weights"][()]; i,j=np.argmin(abs(np.log(p/1e-3))),np.argmin(abs(t-1000)); q=k[i,j]@w; l=1e4/nu
    T[f.split("/")[-1].split(".")[0]]=np.array([q[(l>=a-hw)&(l<a+hw)].mean() if ((l>=a-hw)&(l<a+hw)).any() else 0 for a in x])
for f in sorted(glob.glob(P+"vulcan-retrieval/data/aerosol/*.npz")):
    a=np.load(f)
    for r in (-2,-.5,0.): i=np.argmin(abs(a["log10_r_um"]-r)); T[f.split("/")[-1][:-4]+f" r={10**r:.2g}um"]=np.interp(x,a["wl_um"],a["kappa"][i])
T["step: opaque below 10.0 um"]=(x<10)*1.; T["band 9-10 um only"]=((x>9)&(x<10))*1.
one=np.ones(len(x)); b9=(x>9)&(x<10); b10=(x>10)&(x<11); mean=lambda r,b:(np.linalg.pinv(one[b][:,None])@r[b])[0]
def sc(y): o=(one@Ci@(d-y))/(one@Ci@one); r=d-y-o; return r@Ci@r,o,r
s=lambda r:mean(r,b10)-mean(r,b9); sd=(z["bt"][:,b10].mean(1)-z["bt"][:,b9].mean(1)).std()
for nm,M in (("model with SO2",m),("model without its SO2",mn)):
    c0,o,r=sc(M); print("\n%s: chi2 %.1f for %d bins, offset %+.0f, residual 10-11 minus 9-10 %+.0f +- %.0f, residual at 9-10 %+.0f, at 10-11 %+.0f"%(nm,c0,len(x),o,s(r),sd,mean(r,b9),mean(r,b10)))
    R=[]
    for n,k in T.items():
        if k.max()<=0: continue
        f=lambda la:sc(H*np.logaddexp(M/H,la+np.log(k/k.max()+1e-30)))[0]; g=np.linspace(M.min()/H-4,M.max()/H+8,60); a=g[np.argmin([f(q) for q in g])]; a=minimize_scalar(f,bounds=(a-.3,a+.3),method="bounded").x; y=H*np.logaddexp(M/H,a+np.log(k/k.max()+1e-30)); c,o,r=sc(y); R.append((c-c0,n,s(r),o,(y-M).max()))
    for q in sorted(R)[:14]: print("  %-32s chi2 change %6.1f | residual 10-11 minus 9-10 %+5.0f | offset %+5.0f | largest feature added %4.0f ppm"%(q[1],q[0],q[2],q[3],q[4]))
