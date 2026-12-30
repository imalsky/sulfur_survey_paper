"""Box width of the ERS supreme-SPOON box spectra, measured from their own files: sum their median frame
(7_MISC) about their own order-1 trace (1.1_EXAMPLE_TRACES) over w rows (fractional edges) and divide their
extracted out-of-transit median flux by it. The unknown unit factor is one constant, so at the right width the ratio
is flat along the columns. Residual background in both frames of comparison is listed too (their frame minus ours)."""
import h5py, numpy as np
from astropy.io import fits
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper"
Z=P+"/records/published_spectra/raw/zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload"
b,m=np.load(Z+"/7_MISC/7.1_EXAMPLE_BACKGROUNDS/supreme-SPOON_bkg_and_medframe.npy").astype(float)
with h5py.File(Z+"/1_REDUCTION/1.1_EXAMPLE_TRACES/supreme-SPOON_order_traces.h5") as h: x,y=h["x"][()],h["order_1"][()]
print("trace x range",x.min(),x.max(),"y",y.min(),y.max(),"x[:4]",x[:4])
cen=np.interp(np.arange(2048),x[np.argsort(x)],y[np.argsort(x)])
def box(img,c,w):
    out=np.zeros(img.shape[1]); r=np.arange(img.shape[0])
    for j in range(img.shape[1]):
        lo,hi=c[j]-w/2,c[j]+w/2; wt=np.clip(np.minimum(r+.5,hi)-np.maximum(r-.5,lo),0,1); out[j]=np.nansum(img[:,j]*wt)
    return out
oot=np.r_[0:200,400:518]
for nm in ("box","atoca"):
    with h5py.File(Z+f"/2_STELLAR_SPECTRA/2.1_ALL_STELLAR_SPECTRA/supreme-SPOON_{nm}_stellar_spectra.h5") as h: f=np.nanmedian(h["flux_order_1"][()][oot],0)
    print("==",nm); best=[]
    for off in (-.5,0,.5):
        for w in (20,22,24,25,26,28,30,35,40):
            s=box(m,cen+off,w); r=f/s; c=np.arange(20,2030); r=r[c]; r/=np.nanmedian(r); mad=1.4826*np.nanmedian(np.abs(r-1))
            best.append((mad,w,off,np.nanmedian(f[c]/s[c]),np.nanmedian(r[:500]),np.nanmedian(r[1500:])))
    for q in sorted(best)[:6]: print("  scatter %.5f width %g row offset %+.1f factor %.3f | red-end %.4f blue-end %.4f"%q)
    for w in (25,30,35): print("  width",w,"best scatter %.5f"%min(q[0] for q in best if q[1]==w))
# their median frame against ours (V0 deep frame, production first pass)
S=P+"/data/inhouse_reductions/WASP-39b_SOSS/exotedrf/firstpass/pipeline_outputs_directory/Stage2/jw01366001001_04101_00001_nis_deepframe.fits"
d=fits.getdata(S,1).astype(float); print("our deep",d.shape)
r=(m/d)[50:120,1200:1700]; print("frame ratio on trace",np.nanmedian((m/d)[(m>200)&(d>0)]))
g=np.nanmedian((m/d)[(m>200)&(d>0)])
rows=np.arange(256)[:,None]; bx=np.abs(rows-cen[None])<=12.5
for lo,hi in ((10,300),(300,600),(600,720),(720,1000),(1000,1400),(1400,2000)):
    s=slice(lo,hi); k=bx[:,s]; df=(m-g*d)[:,s]; far=(np.abs(rows-cen[None])>40)[:,s]&(rows>200)
    print(f"cols {lo}-{hi}: their-ours in 25-row box {np.nanmedian(df[k]):+.3f} DN/s/pix (mean {np.nanmean(df[k]):+.3f}); rows>200 {np.nanmedian(df[far]):+.3f}; box mean flux {np.nanmean(m[:,s][k]):.1f}")
