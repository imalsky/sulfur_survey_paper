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
    for a0,b0 in ((222,242),(242,262),(262,290),(290,320),(222,320)):
        k=np.arange(a0,b0); x=1/(LB[:,k].mean(1)*T); y=np.nanmean(I[:,k]/LB[:,k][:,:,None],1)-1; y=np.where(np.isfinite(y),y,0); AA=np.column_stack([np.ones(len(J)),x])*W[:,None]; g=np.linalg.lstsq(AA,y*W[:,None],rcond=None)[0]
        P={}
        for v,(M,Tv) in VV.items(): L=np.nanmean(M[k][:,BG]); P[v]=(np.nanmean(M[k],0)-L,L*(g[0]+g[1]/(L*Tv)))
        line="rows %d-%d "%(a0,b0-1); IN=(c>=12)&(c<=60)
        for v in ("W39","H12"):
            for rf in ("W107","W80","H209"):
                p,e=P[v]; q,er=P[rf]
                def des(z):  # linear terms: a*ref, k*(e-...), constant, broadening
                    cs=CubicSpline(c,np.where(np.isfinite(q),q,0)); u=c-z; return np.column_stack([cs(u),np.where(1,e-(p[IN].max()/q[IN].max())*CubicSpline(c,er)(u),0),np.ones(72),cs(u,2),cs(u,1)*(u-36)])[IN]
                best=min(((lambda A:(np.sum((p[IN]-A@np.linalg.lstsq(A,p[IN],rcond=None)[0])**2),z))(des(z)) for z in np.arange(-.6,.601,.02))); A=des(best[1]); s_=np.linalg.lstsq(A,p[IN],rcond=None)[0]; r=p[IN]-A@s_; er_=np.sqrt(r@r/(IN.sum()-6)*np.linalg.pinv(A.T@A)[1,1]); line+="| %s/%s %.2f(%.2f) "%(v,rf,s_[1],er_)
        print(line)
        if not flat:   # what a free level should give, columns 28-44, against the box
            K=(c>=28)&(c<=44); AP=abs(c-36)<=5; o=[]
            for v,d in (("W39",.0211),("H12",.0184),("W80",.0293),("W107",.0205),("H209",.0146)):
                pp,e=P[v]; L=np.nanmean(VV[v][0][k][:,BG]); X=np.column_stack([pp,np.ones(72)])[K]; w=1/(pp+L)[K]; H=np.linalg.solve((X*w[:,None]).T@X,(X*w[:,None]).T)[0]; o.append("%s %+.0f"%(v,1e6*d*(e[AP].sum()/pp[AP].sum()-H@e[K])))
            print("     predicted free level minus box, ppm, k = 1:"," ".join(o))
