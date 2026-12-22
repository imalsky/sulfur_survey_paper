"""Is the blank-sky light under the trace in the star visits? profile_v - L_v = a*(ref - L_ref - k*e_ref) shifted + k*e_v (+ constant), e from the blank-sky model at each visit's L and ramp length. k = 1: there, at the sky's level."""
import json,numpy as np; from astropy.io import fits; from scipy.interpolate import CubicSpline; from scipy.optimize import least_squares
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39drop/"; c=np.arange(72); BG=((c>=11)&(c<25))|((c>=48)&(c<61))
fl=fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_flat_0789.fits",1).astype(float); fl=np.where(np.isfinite(fl)&(fl>0),fl,1)
J=[d for d in json.load(open(B+"blank/res.json")) if "KELT" not in d["target"] and "ZZ" not in d["target"]]; Z=np.load(B+"blank/mean.npz"); T=np.array([d["tint"] for d in J]); IB=np.array([Z[d["file"]] for d in J]); W=np.sqrt(np.minimum(T/16,1))
for flat in (0,1):
    G=fl if flat else np.ones_like(fl); I=IB/G; LB=np.nanmean(I[:,:,BG],2); VV={}
    for v in ("W39","H12","W80","W107","H209"):
        m=np.load(D+v+"_meta.npz"); r=m["ramp"].astype(float); n=len(r); a=max(1,int(.2*n)); M=np.full((416,72),np.nan); M[180:330]=(r[n-2]-r[a])/((n-2-a)*float(m["tg"])); VV[v]=(M/G,n*float(m["tg"]))
    print("flat applied" if flat else "no flat")
    for a0,b0 in ((222,242),(242,262),(262,290),(290,320)):
        k=np.arange(a0,b0); x=1/(LB[:,k].mean(1)*T); y=np.nanmean(I[:,k]/LB[:,k][:,:,None],1)-1; y=np.where(np.isfinite(y),y,0); AA=np.column_stack([np.ones(len(J)),x])*W[:,None]; g=np.linalg.lstsq(AA,y*W[:,None],rcond=None)[0]
        P={}
        for v,(M,Tv) in VV.items(): L=np.nanmean(M[k][:,BG]); P[v]=(np.nanmean(M[k],0)-L,L*(g[0]+g[1]/(L*Tv)))
        line="rows %d-%d "%(a0,b0-1)
        for v,rf in (("W39","H209"),("W39","W107"),("W39","W80"),("H12","H209"),("H12","W107"),("H12","W80")):
            p,e=P[v]; q,er=P[rf]
            for IN,nm in (((c>=26)&(c<=46),"in"),((c>=12)&(c<=60),"wide")):
                def res(z,full=False):
                    m=z[0]*CubicSpline(c,np.where(np.isfinite(q),q,0)-z[1]*er)(c-z[2])+z[1]*e+(z[3] if nm=="wide" else 0); return (p-m)[IN]/p[IN].max()
                s=least_squares(res,[p[IN].max()/q[IN].max(),.5,0,0],x_scale=[p[IN].max()/q[IN].max(),1,.1,1]); H=s.jac.T@s.jac+1e-14*np.eye(4); er_=np.sqrt(np.linalg.pinv(H)[1,1]*2*s.cost/(IN.sum()-4)); line+="| %s/%s %s %.2f(%.2f) "%(v,rf,nm,s.x[1],er_)
        print(line)
