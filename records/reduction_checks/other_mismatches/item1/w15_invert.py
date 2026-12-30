import numpy as np, h5py, batman
from scipy.optimize import least_squares
B='/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_14779026/light_curves_and_models/Eureka_r1/Eureka_WASP-15_R100_lightcurves.h5'
h=h5py.File(B)
PER=3.75209970
for det in ('NRS1','NRS2'):
    t=h[f"{det}_time"][:]; ok=np.isfinite(t); t=t[ok]
    p=batman.TransitParams(); p.t0=60336.17;p.per=PER;p.rp=.1;p.a=7.6;p.inc=86.;p.ecc=0.;p.w=90.;p.limb_dark='quadratic';p.u=[.3,.2]
    M=batman.TransitModel(p,t)
    def f(x,tm):
        p.rp,p.u,p.t0,p.a,p.inc=x[0],[x[1],x[2]],60336.0+x[3],x[4],x[5]
        return M.light_curve(p)-tm
    for i in (0,5,10,15,20,25):
        tm=h[f"{det}_transit_models"][i][ok]; w=tm<1; tc=t[w].mean()-60336.0
        best=None
        for a0 in (5.,6.,7.,7.5,8.):
          for b in (0.3,0.6,0.8):
            inc0=np.degrees(np.arccos(b/a0))
            r=least_squares(f,[.095,.3,.2,tc,a0,inc0],args=(tm,),x_scale=[.01,.1,.1,.001,.5,1.],xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=2000)
            if best is None or r.cost<best.cost: best=r
        print(det,i,np.round(best.x,6),np.abs(best.fun).max(),flush=True)
