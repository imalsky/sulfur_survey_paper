"""Is the blank-sky excess under the trace (obs 2) also there during the transit visit? W39 column profile = a * bright star profile (shifted) + b * sky excess. b = 1: detector structure, present in both; b = 0: light left by the star. Mean ramps, no flat, and with the flat."""
import numpy as np; from astropy.io import fits; from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
z=np.load("sky2.npz"); fl=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1)[180:330,:72].astype(float); c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61)); IN=(c>=26)&(c<=46); AP=abs(c-36)<=5
def img(tag,g0f=.2):
    m=np.load(tag+"_meta.npz"); r=m["ramp"].astype(float); n=r.shape[0]; a=max(1,int(g0f*n)); return (r[n-2]-r[a])/((n-2-a)*float(m["tg"]))
I={k:img(k) for k in ("W39","W107","H209","W80","H12")}; sk=z["sk"][:,180:330]
for flat in (False,True):
    f=fl if flat else 1.; print("flat applied" if flat else "no flat")
    q=[np.where(np.isfinite(s/f),s/f,np.nan) for s in sk]; S=np.nanmean(q,0); lev=np.nanmean(S[:,BG],1); S=S-lev[:,None]; s1=[k-np.nanmean(k[:,BG],1)[:,None] for k in q]
    R={k:(v/f)-np.nanmean((v/f)[:,BG],1)[:,None] for k,v in I.items()}
    for a,b in ((222,242),(242,262),(262,290),(290,320)):
        r=slice(a-180,b-180); F=np.nansum(np.nanmean(R["W39"][r],0)[AP]); ex=np.array([np.nansum(np.nanmean(k[r],0)[AP]) for k in s1]); out="rows %d-%d sky excess in the box %+.2f +- %.2f %% of the star | b:"%(a,b-1,100*ex.mean()/F,100*ex.std(ddof=1)/10**.5/F); y=np.nanmean(R["W39"][r],0); e=np.nanmean(S[r],0)
        for k in ("H209","W107","W80","H12"):
            p=np.nanmean(R[k][r],0); cs=CubicSpline(c,p)
            def sol(d): A=np.column_stack([cs(c-d),e])[IN]; q_,*_=np.linalg.lstsq(A,y[IN],rcond=None); return ((y[IN]-A@q_)**2).sum(),q_,A
            m=minimize_scalar(lambda d:sol(d)[0],bounds=(-.6,.6),method="bounded"); v,q_,A=sol(m.x); er=np.sqrt(v/(IN.sum()-3)*np.linalg.inv(A.T@A)[1,1]); out+=" %s %.2f +- %.2f (shift %+.2f)"%(k,q_[1],er,m.x)
        print(out)
