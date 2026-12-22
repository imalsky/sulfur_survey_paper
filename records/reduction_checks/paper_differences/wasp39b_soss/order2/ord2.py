"""Order 2 slope, everything linear in the light-curve difference. Sets on the ERS wavelength of each column: ours (stated recipe + hot-pixel fill, CRDS position), ERS box, ERS ATOCA, nirHiss, our own-trace box."""
import sys; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"; sys.path[:0]=[O+p for p in ("/overnight/soss","/depth_offsets","/depth_offsets/round2")]
import numpy as np,h5py; from astropy.io import fits; import bootlib as X,lib as L,run_wasp39b as W,wasp39_soss_stage3 as S3
v=L.our_visit("WASP-39b_SOSS","order2"); lo,hi,x=v["lo"],v["hi"],v["wave"]; wr=1/(v["e_ours"]**2+v["e_pub"]**2); orb=W.carter_orbit(v["orbit"]["t0"])
with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order2/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h: rl,ro=h["exotic-ld_quad"][()].astype(float),h["wave_low"][()].astype(float)
U=rl[[int(np.argmin(abs(ro-a))) for a in lo]]; D={}
for n,p in (("ours","emul7/paper_badpix/crds_wl.fits"),("ours_nofill","emul7/paper/crds_wl.fits"),("ours_owntrace","emul7/paper_badpix/own.fits")):
    with fits.open(p) as f: a=f[7].data.astype(float); a=a if a.shape[1]==2048 else a.T; D[n]=(.5*(f[5].data+f[6].data)[0].astype(float),a); t=f[9].data.astype(float)
t=t-2400000.5 if t[0]>2.4e6 else t; nt=len(t)
for n in ("supreme-SPOON_box","supreme-SPOON_atoca","nirHiss"):
    with h5py.File(f"{S3.S}/{n}_stellar_spectra.h5") as h: F=h["flux_order_2"][()].astype(float); wl=.5*(h["wavelength_lower_order_2"][0]+h["wavelength_upper_order_2"][0]) if "wavelength_lower_order_2" in h else h["wavelength_order_2"][()].astype(float)
    if F.shape[0]<nt: g=np.delete(np.arange(537),[42,70,71,72,96,170,179,182,225,257,262,294,343,364,383,403,457,468,471]); Q=np.full((nt,F.shape[1]),np.nan); Q[g]=F; F=Q
    D[n.replace("supreme-SPOON_","")]=(wl,F)
print({k:(a[0].shape,a[1].shape,round(float(np.nanmin(a[0])),3)) for k,a in D.items()},"bins",len(lo),lo[0],hi[-1])
tm=(t-t.mean()); base=np.r_[0:180,410:nt]
def design(u,kind):
    d=.0212; h=1e-5; T=lambda d_,u_:X.transit(t,orb,u_,np.sqrt(d_)); T0=T(d,u); c=[(T(d+h,u)-T(d-h,u))/(2*h)]; pr=[0.]
    if kind=="paper":
        for i in (0,1): e=np.zeros(2); e[i]=1e-3; c.append((T(d,u+e)-T(d,u-e))/2e-3); pr.append(100.)
    c+=[T0,T0*tm]; pr+=[0.,0.]
    if kind=="quad": c.append(T0*tm**2); pr.append(0.)
    return np.array(c).T,np.array(pr)
des={k:[design(u,k) for u in U] for k in ("lin","quad","paper")}
def units(wl,scheme):
    out=[]
    for k,(a,b) in enumerate(zip(lo,hi)):
        i=np.flatnonzero((wl>=a)&(wl<b))
        if scheme=="R100": out.append((k,i))
        elif scheme=="1px": out+=[(k,i[j:j+1]) for j in range(len(i))]
        elif scheme in ("even","odd"): i=i if i[0]%2==(scheme=="odd") else i[1:]; out+=[(k,i[j:j+2]) for j in range(0,len(i)-1,2)]
        else: s=int(scheme[4:]); out+=[(k,i[j:j+2]) for j in range(s,len(i)-1,2)]
    return out
def lc(F,i):
    y=np.nansum(F[:,i],1); y[np.logical_not(np.isfinite(F[:,i]).any(1))]=np.nan; return y/np.nanmedian(y[base])
def bad(y): return S3.clip5(np.where(np.isfinite(y),y,1.))|np.logical_not(np.isfinite(y))
def compare(A,B,kind,scheme,drop=()):
    """per unit: bin, wavelength, influence matrix row (acts on dy), dy; returns arrays"""
    wa,Fa=D[A]; wb,Fb=D[B]; same=len(wa)==len(wb) and np.nanmax(abs(np.nan_to_num(wa-wb)))<1e-4; ua=units(wa,scheme); ub=ua if same else units(wb,scheme)
    if not same: assert scheme=="R100"
    K=[];Hs=[];DY=[];SD=[];wh=None
    if kind=="paper":
        ia=np.unique(np.concatenate([i for _,i in ua])); ib=np.unique(np.concatenate([i for _,i in ub])); ya,yb=lc(Fa,ia),lc(Fb,ib); g=np.logical_not(bad(ya)|bad(yb)); J,p=des["quad"][len(U)//2]; J=J[:,:3]; s=1.4826*np.median(abs(np.diff(ya[g])))/2**.5; V=np.linalg.inv((J*g[:,None]).T@J/s**2); Hw=V@(J*g[:,None]).T/s**2; wh=(Hw[1:3],V[1:3,1:3],np.where(g,ya-yb,0))
    for (k,i),(k2,i2) in zip(ua,ub):
        assert k==k2; i=np.array([q for q in i if q not in drop]); 
        if not len(i): continue
        i2=i if same else i2; ya,yb=lc(Fa,i),lc(Fb,i2)
        if not np.isfinite(ya).any() or not np.isfinite(yb).any(): continue
        g=np.logical_not(bad(ya)|bad(yb)); J,p=des[kind][k]; s=1.4826*np.median(abs(np.diff(yb[g])))/2**.5; N=(J*g[:,None]).T@J/s**2+np.diag(p); H=(J*g[:,None]).T/s**2
        if kind=="paper": Q=np.linalg.inv(wh[1]); N[3:,3:]+=Q; V=np.linalg.inv(N); h=(V@H)[0]; hw=(V[:,3:]@Q)[0]@wh[0]
        else: V=np.linalg.inv(N); h=(V@H)[0]; hw=None
        K.append(k); Hs.append((h,hw)); DY.append(np.where(g,ya-yb,0)); SD.append(V[0,0]**.5)
    return np.array(K),Hs,np.array(DY),np.array(SD),wh
def bins(K,val,SD):   # val: (..., unit) -> (..., bin) inverse-variance
    w=1/SD**2; out=np.full(val.shape[:-1]+(len(lo),),np.nan)
    for k in range(len(lo)):
        m=K==k
        if m.any(): out[...,k]=(val[...,m]*w[m]).sum(-1)/w[m].sum()
    return out
def score(A,B,kind,scheme,idx,drop=(),wt=None):
    K,Hs,DY,SD,wh=compare(A,B,kind,scheme,drop); h=np.array([a for a,_ in Hs]); d=(h*DY).sum(1); lvl=None
    if wh is not None: hw=np.array([b for _,b in Hs]); d=d+hw@wh[2]
    # residuals of the difference: remove the linear fit (transit, 1, t)
    r=np.empty_like(DY)
    for j,k in enumerate(K): J=des["quad" if kind=="quad" else "lin"][k][0]; g=DY[j]!=0; c,*_=np.linalg.lstsq(J[g],DY[j][g],rcond=None); r[j]=np.where(g,DY[j]-J@c,0)
    b=np.array([(h*r[:,q]).sum(1) for q in idx])
    if wh is not None: J=des["lin"][len(U)//2][0]; g=wh[2]!=0; c,*_=np.linalg.lstsq(J[g],wh[2][g],rcond=None); rw=np.where(g,wh[2]-J@c,0); b=b+np.array([hw@rw[q] for q in idx])
    D_,B_=bins(K,d,SD)*1e6,bins(K,b,SD)*1e6; ok=np.isfinite(D_); w=np.where(ok,wr if wt is None else wt,0); xm=(w*x).sum()/w.sum(); s=w*(x-xm)/(w*(x-xm)**2).sum(); m=w/w.sum(); z=np.nan_to_num
    return z(D_)@s,(z(B_)@s),z(D_)@m,(z(B_)@m),D_,B_
if __name__=="__main__":
    idx=X.blocks(nt,20,1500,np.random.default_rng(3)); R={}
    for kind in ("lin","quad","paper"):
        for sch in ("R100","1px","even","odd"):
            for wn in ("rec","iv"):
                q=score("ours","box",kind,sch,idx) if wn=="rec" else score("ours","box",kind,sch,idx,wt=np.nan_to_num(1/np.nanvar(q[5],0))); R[kind,sch,wn]=q; print("ours-box %-6s %-5s weights %-3s slope %+6.0f +- %3.0f (%+.1f)  mean %+5.1f +- %.1f"%(kind,sch,wn,q[0],q[1].std(),q[0]/q[1].std(),q[2],q[3].std()),flush=True)
    z=np.array([q[0]/q[1].std() for q in R.values()]); Z=np.array([(q[1]-q[1].mean())/q[1].std() for q in R.values()]); mx=abs(Z).max(0)
    print("largest |z| of 24 versions %.2f; chance of one as large %.4f; median |z| %.2f, chance %.4f; eigenvalues of the correlation %s"%(abs(z).max(),(mx>=abs(z).max()).mean(),np.median(abs(z)),(np.median(abs(Z),0)>=np.median(abs(z))).mean(),np.round(np.linalg.eigvalsh(np.corrcoef(Z))[::-1][:4],1)))
    print("\nall pairs, R100, slope (mean)"); N=["ours","ours_nofill","ours_owntrace","box","atoca","nirHiss"]
    for kind in ("lin","quad","paper"):
        for i,a in enumerate(N):
            for b in N[i+1:]:
                try: q=score(a,b,kind,"R100",idx); print("%-6s %-13s - %-13s slope %+6.0f +- %3.0f (%+.1f) mean %+6.1f +- %.1f"%(kind,a,b,q[0],q[1].std(),q[0]/q[1].std(),q[2],q[3].std()),flush=True)
                except Exception as e: print(kind,a,b,"failed",repr(e)[:80])
    # single columns
    K,Hs,DY,SD,_=compare("ours","box","lin","1px"); u=units(D["ours"][0],"1px"); d=np.array([(h*y).sum() for (h,_),y in zip(Hs,DY)])*1e6; e=np.array([np.std([(h*(y-np.median(y)))[q].sum() for q in idx[:200]]) for (h,_),y in zip(Hs,DY)])*1e6
    w=wr[K]/np.array([(1/SD[K==k]**2).sum() for k in range(len(lo))])[K]/SD**2; w=w/w.sum(); xb=x[K]; xm=(w*xb).sum(); s=w*(xb-xm)/(w*(xb-xm)**2).sum(); c=s*d; j=np.argsort(-abs(c))[:25]; cols=np.array([i[0] for _,i in u if len(i)])[:len(K)]
    print("\nslope from single columns %+.0f; largest contributions (column, um, depth difference, its error, contribution)"%c.sum()); [print(cols[a],round(float(D['ours'][0][cols[a]]),4),round(d[a]),round(e[a]),round(c[a],1)) for a in j]
    print("without the 5,10,20 largest |d/e|:",[round(float((lambda k:(lambda ww,: ((ww*(xb-(ww*xb).sum()/ww.sum()))@d)/((ww*(xb-(ww*xb).sum()/ww.sum())**2).sum()))(np.where(k,w,0)))(abs(d/e)<np.sort(abs(d/e))[-n])),0) for n in (5,10,20)])
    # slope-projected difference light curve
    K,Hs,DY,SD,_=compare("ours","box","lin","R100"); wt=wr[K]; xm=(wt*x[K]).sum()/wt.sum(); s=wt*(x[K]-xm)/(wt*(x[K]-xm)**2).sum(); y=s@DY*1e6; T=des["lin"][12][0]; print("\nslope-projected ours/box - 1 (ppm/um), 27 blocks of 20 integrations; transit is 200-400 or so"); print([int(np.mean(y[a:a+20])) for a in range(0,537,20)]); print("transit depth shape",[round(float(T[a:a+20,0].mean()),1) for a in range(0,537,20)])
    np.savez("ord2.npz",proj=y,x=x,D=R["lin","R100","rec"][4])
