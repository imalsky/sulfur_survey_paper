"""Depth against aperture position, width and edge rule from one saved cube, order 1: ap25/ap35 with correct pixel edges about our trace (own), our trace less 0.5 row (hm), the CRDS trace (crds), and exoTEDRF's own edge rule (exo: pixel k spans k..k+1, and the lower partial pixel is taken from the wrong row).
Paired bootstrap of each against exo25 (= our Stage 3), and correlation of the residuals with the ERS residuals."""
import sys,os; O="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch"
for p in ("/overnight/soss","/depth_offsets","/depth_offsets/round2"): sys.path.insert(0,O+p)
import h5py,glob,numpy as np,pandas as pd; from astropy.io import fits
import bootlib as X, lib as L, run_wasp39b as W, wasp39_soss_stage3 as S3
R=sys.argv[1]; c=np.load(R+"/cube.npy",mmap_mode="r"); s3=R+"/pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits"; y=np.arange(256)[:,None]; x_=np.arange(2048)
A="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/firstpass/"; d=pd.read_csv(glob.glob(A+"pipeline_outputs_directory/Stage2/*centroids.csv")[0],comment="#"); own=np.full(2048,np.nan); own[d.xpos.astype(int)]=d["ypos o1"]
with fits.open("/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_0023.fits") as h: q=h[1].data; s=np.argsort(q["X"]); crds=np.interp(x_,q["X"][s].astype(float),q["Y"][s].astype(float))
def frac(t,w): return np.nan_to_num(np.clip(np.minimum(y+.5,t+w/2)-np.maximum(y-.5,t-w/2),0,1))
def exo(t,w):
    u,l=t+w/2,t-w/2; g=((y>=np.ceil(l))&(y<np.floor(u))).astype(float); g+=(y==np.floor(u))*(u%1)+(y==np.ceil(l))*(1-l%1); return np.nan_to_num(g)
G={"exo25":exo(own,25),"exo35":exo(own,35),"own25":frac(own,25),"own35":frac(own,35),"hm25":frac(own-.5,25),"hm35":frac(own-.5,35),"crds25":frac(crds,25),"crds35":frac(crds,35),"own+1_25":frac(own+1,25),"own+1_35":frac(own+1,35)}
with fits.open(s3) as f: wl=.5*(f[1].data+f[2].data)[0]; st=f[3].data.astype(float); er=f[4].data.astype(float); t=f[9].data.astype(float)
t=t-2400000.5 if t[0]>2.4e6 else t; F={k:np.empty((537,2048)) for k in G}
for i in range(537):
    a=np.nan_to_num(np.array(c[i]))
    for k,g in G.items(): F[k][i]=(a*g).sum(0)
from scipy.ndimage import median_filter
for k in F:   # exoTEDRF's own time clip, 5 sigma in a window of 5
    m=median_filter(F[k],size=(5,1)); r=abs(F[k]-m); s=np.median(abs(np.diff(F[k],axis=0)),0)*1.05; F[k]=np.where(r>5*s,m,F[k])
F["stage3"]=st; v=L.our_visit("WASP-39b_SOSS","order1"); lo,hi,x=v["lo"],v["hi"],v["wave"]; w=1/(v["e_ours"]**2+v["e_pub"]**2); orb=W.carter_orbit(v["orbit"]["t0"])
with h5py.File(f"{W.ZEN}/3_SPECTROSCOPIC_LIGHT_CURVES/NIRISS_SOSS_Order1/R100/S4_wasp39b_ap0_bg0_LCData.h5") as h: rl,ro=h["exotic-ld_quad"][()].astype(float),h["wave_low"][()].astype(float)
U=rl[[int(np.argmin(abs(ro-a))) for a in lo]]; lc={k:S3.binned(None,wl,f,er,lo,hi)[:2] for k,f in F.items()}
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: lc["ERS"]=S3.binned(None,.5*(h["wavelength_lower_order_1"][0]+h["wavelength_upper_order_1"][0]),h["flux_order_1"][()],h["flux_err_order_1"][()],lo,hi)[:2]
m={k:np.array([S3.clip5(q) for q in s[0]]) for k,s in lc.items()}; S=X.stats(x,w,[(x>=a)&(x<b) for a,b in ((2.07,2.9),(1.6,2.07),(1.3,1.6),(.8,1.3))]); T=S[:2]; sm=lambda r:np.array([np.convolve(q,np.ones(10)/10,"valid") for q in r])
def run(a,b,Ls=(5,20,40)):
    M=m[a]|m[b]; e=lc["stage3"][1]; sa,sb=X.fitset(t,lc[a][0],e,M,orb,U),X.fitset(t,lc[b][0],e,M,orb,U); D=S@(sa[0]-sb[0])*1e6; er_=np.max([(X.boot(sa,sb,X.blocks(537,l,1000,np.random.default_rng(l)))@S.T).std(0) for l in Ls],0)
    cc=np.median([np.corrcoef(p[g],q[g])[0,1] for p,q,g in zip(sa[2],sb[2],np.logical_not(M))]); c10=np.median([np.corrcoef(p,q)[0,1] for p,q in zip(sm(sa[2]),sm(sb[2]))])
    print(f"{a:>9} - {b:<7}"+" ".join(f"{n} {i:+6.1f}+-{j:4.1f}" for n,i,j in zip(("mean","slope","2.07-2.8","1.6-2.07","1.3-1.6","0.9-1.3"),D,er_))+f" | residual correlation {cc:.3f}, 10-point means {c10:.3f}",flush=True)
for k in list(F): run(k,"ERS")
print(); [run(k,"stage3") for k in ("exo25",)]; [run(k,"exo35") for k in ("own35","hm35","crds35","own+1_35","exo25","own25","hm25")]
np.savez("aperture_lc.npz",t=t,x=x,**{k:s[0] for k,s in lc.items()})
