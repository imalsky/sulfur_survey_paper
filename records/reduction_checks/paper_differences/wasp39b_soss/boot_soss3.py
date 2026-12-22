"""Item 1: ours (variants) minus each ERS light-curve set, order 1, 108 bins, with paired block-bootstrap errors.
usage: boot_soss.py lin|quad NAME=path ...   (our Stage 3 box spectra)"""
import sys; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"
for p in ("/overnight/soss","/depth_offsets","/depth_offsets/round2"): sys.path.insert(0,O+p)
import h5py, os, numpy as np; OR=int(os.environ.get("ORD","1")); K=4*(OR-1)
from astropy.io import fits
import bootlib as X, lib as L, run_wasp39b as W, wasp39_soss_stage3 as S3
quad=sys.argv[1]=="quad"; paths=dict(a.split("=",1) for a in sys.argv[2:]); bad=lambda a: np.logical_not(np.isfinite(a))
v=L.our_visit("WASP-39b_SOSS",f"order{OR}"); lo,hi,x=v["lo"],v["hi"],v["wave"]; w=1/(v["e_ours"]**2+v["e_pub"]**2)
with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order{OR}/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h:
    rl,ro=h["exotic-ld_quad"][()].astype(float),h["wave_low"][()].astype(float)
U=rl[[int(np.argmin(abs(ro-a))) for a in lo]]; orb=W.carter_orbit(v["orbit"]["t0"]); lc={}
for n,p in paths.items():
    with fits.open(p) as f:
        lc[n]=S3.binned(None,np.nanmedian(.5*(f[1+K].data+f[2+K].data),0),f[3+K].data.astype(float),f[4+K].data.astype(float),lo,hi)[:2]; t=f[9].data.astype(float)
t=t-2400000.5 if t[0]>2.4e6 else t
for n in ("supreme-SPOON_box","supreme-SPOON_atoca","nirHiss"):
    with h5py.File(f"{S3.S}/{n}_stellar_spectra.h5") as h:
        F,E=h[f"flux_order_{OR}"][()],h[f"flux_err_order_{OR}"][()]; two=f"wavelength_lower_order_{OR}" in h
        wl=.5*(h[f"wavelength_lower_order_{OR}"][0]+h[f"wavelength_upper_order_{OR}"][0]) if two else h[f"wavelength_order_{OR}"][()]
    f,e,nc=S3.binned(None,wl,F,E,lo,hi)
    if n=="supreme-SPOON_box": Fm=np.nanmedian(f,1)/nc
    if f.shape[1]<len(t):   # nirHiss deleted 19 integrations (its notebook, badinds)
        good=np.delete(np.arange(537),[42,70,71,72,96,170,179,182,225,257,262,294,343,364,383,403,457,468,471]); assert len(good)==f.shape[1] and len(t)==537
        ff=np.full((len(f),len(t)),np.nan); ee=ff.copy(); ff[:,good]=f; ee[:,good]=e; f,e=ff,ee
    lc[n]=(f,e)
mask={k:np.array([S3.clip5(q) for q in s[0]]) for k,s in lc.items()}
qs=np.digitize(Fm,np.percentile(Fm,[25,50,75])); S=X.stats(x,w,[qs==q for q in range(4)]); rng=np.random.default_rng(1); names=list(lc)
print("quartiles",[f"{x[qs==q].min():.2f}-{x[qs==q].max():.2f}" for q in range(4)],"baseline","quadratic" if quad else "linear","; error = largest of block lengths 5,10,20,40 integrations (55 s each)")
def run(a,b,Ls=(5,10,20,40)):
    m=mask[a]|mask[b]|bad(lc[a][0])|bad(lc[b][0]); sa,sb=(X.fitset(t,lc[k][0],lc[k][1],m,orb,U,quad) for k in (a,b)); dd=(sa[0]-sb[0])*1e6; val=S@dd
    sd=[(X.boot(sa,sb,X.blocks(len(t),l,2000,rng))@S.T).std(0) for l in Ls]; e=np.max(sd,0); f=lambda i:f"{val[i]:+6.1f}+-{e[i]:4.1f}"
    print(f"{a:>19} - {b:<19} mean {f(0)}  slope {f(1)} ({val[1]/e[1]:+.1f} sig)  Q0 {f(2)} Q1 {f(3)} Q2 {f(4)} Q3 {f(5)} | slope err by block "+"/".join(f"{s[1]:.1f}" for s in sd),flush=True)
for i,a in enumerate(names):
    for b in names[i+1:]:
        if b in ("V5","emulctl","supreme-SPOON_box","supreme-SPOON_atoca","nirHiss"): run(a,b)
