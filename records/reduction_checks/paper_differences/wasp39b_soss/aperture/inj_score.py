"""Injected minus uninjected depth against the exact expectation (the uninjected light curves plus (f-1) times their out-of-transit flux, which is what inject_star.py adds, refitted). usage: inj_score.py lin|quad LABEL=injected.fits,original.fits ...   env ORD"""
import sys,os; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"
for p in ("/overnight/soss","/depth_offsets","/depth_offsets/round2"): sys.path.insert(0,O+p)
import h5py,numpy as np; from astropy.io import fits
import bootlib as X, lib as L, run_wasp39b as W, wasp39_soss_stage3 as S3
OR=int(os.environ.get("ORD","1")); K=4*(OR-1); quad=sys.argv[1]=="quad"; D=float(os.environ.get("DELTA","0.01"))
v=L.our_visit("WASP-39b_SOSS",f"order{OR}"); lo,hi,x=v["lo"],v["hi"],v["wave"]; w=1/(v["e_ours"]**2+v["e_pub"]**2); orb=W.carter_orbit(v["orbit"]["t0"])
with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order{OR}/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h: rl,ro=h["exotic-ld_quad"][()].astype(float),h["wave_low"][()].astype(float)
U=rl[[int(np.argmin(abs(ro-a))) for a in lo]]
def get(p):
    with fits.open(p) as f: t=f[9].data.astype(float); return S3.binned(None,np.nanmedian(.5*(f[1+K].data+f[2+K].data),0),f[3+K].data.astype(float),f[4+K].data.astype(float),lo,hi)[:2]+(t-2400000.5 if t[0]>2.4e6 else t,)
for a in sys.argv[2:]:
    n,pp=a.split("="); (f1,e1,t),(f0,e0,_)=(get(p) for p in pp.split(",")); m=np.array([S3.clip5(q)|S3.clip5(r) for q,r in zip(f0,f1)]); fr=np.array([X.transit(t,orb,u,np.sqrt(.0212+D))/X.transit(t,orb,u,np.sqrt(.0212)) for u in U])
    s1=X.fitset(t,f1,e0,m,orb,U,quad); s2=X.fitset(t,f0+(fr-1)*np.array([np.nanmedian(f[(abs(g-1)<1e-12)&np.isfinite(f)]) for f,g in zip(f0,fr)])[:,None],e0,m,orb,U,quad); s0=X.fitset(t,f0,e0,m,orb,U,quad); d=(s1[0]-s2[0])*1e6; want=(s2[0]-s0[0])*1e6
    Fm=np.nanmedian(f0,1); qs=np.digitize(np.array([np.nanmedian(f0[k])/max(1,(hi-lo)[k]) for k in range(len(lo))]),[0]); edges=[(2.07,2.9),(1.6,2.07),(1.3,1.6),(.8,1.3)] if OR==1 else [(.75,.9),(.7,.75),(.65,.7),(.6,.65)]
    S=X.stats(x,w,[(x>=a)&(x<b) if ((x>=a)&(x<b)).any() else np.ones(len(x),bool) for a,b in edges]); rng=np.random.default_rng(2); e=np.max([(X.boot(s1,s2,X.blocks(len(t),l,1000,rng))@S.T).std(0) for l in (5,20,40)],0); q=S@d; sc=.0212/D
    print(f"[order {OR} {sys.argv[1]}] {n}: injected {S[0]@want:.0f} ppm; recovered minus injected mean {q[0]:+.2f}+-{e[0]:.2f}, slope {q[1]:+.2f}+-{e[1]:.2f} ppm/um, "+" ".join(f"{a}-{b}um {r:+.2f}+-{g:.2f}" for (a,b),r,g in zip(edges,q[2:],e[2:]))+f" | scaled to the real transit (x{sc:.2f}): mean {sc*q[0]:+.1f}, slope {sc*q[1]:+.1f}+-{sc*e[1]:.1f}, reddest {sc*q[2]:+.1f}+-{sc*e[2]:.1f}",flush=True)
    np.savez(f"inj_{n}_o{OR}_{sys.argv[1]}.npz",wave=x,d=d,want=want)
