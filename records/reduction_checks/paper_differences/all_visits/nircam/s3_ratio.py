"""Stage 3 products before (revision 1) and after (revision 2, row subtraction) on the same raw data: the white-light
transit depth change at a fixed orbit, the level subtracted per row (median frame difference), and the sky level change."""
import sys, glob, json, numpy as np, h5py, batman
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C
from scipy.optimize import least_squares
t=sys.argv[1]; top=L.topdir(t); s=C.load_settings(t,"nrcalong")
dirs=sorted(glob.glob(f"{top}/nrcalong/Stage3/S3_*")); do,dn=dirs[0],dirs[-1]
def ld(d):
    h=h5py.File(glob.glob(d+"/*/*SpecData.h5")[0],"r"); return {k:np.asarray(h[k][:]) for k in h.keys()}
o,n=ld(do),ld(dn); print(t,do.split('/')[-1],dn.split('/')[-1])
assert np.allclose(o["time"],n["time"]); tt=o["time"]
oro=L.orbit_of(L.old_orbit_record(t)); per=s["period"]
kept=L.driver_kept(s,L.topdir(t),tt)
def depth(spec,err):
    f=np.nansum(spec,axis=1); e=np.sqrt(np.nansum(err**2,axis=1))
    g=kept&np.isfinite(f)&(f>0); f=f/np.median(f[g]); e=e/np.median(np.nansum(spec,axis=1)[g])
    q=batman.TransitParams(); q.t0,q.per,q.a,q.inc,q.ecc,q.w=oro["t0"],per,oro["a"],oro["inc"],0.,90.
    q.rp,q.limb_dark,q.u=0.12,"quadratic",[0.3,0.2]; m=batman.TransitModel(q,tt[g]); x=tt[g]-tt[g].mean()
    def r(p): q.rp=p[0]; return (m.light_curve(q)*(p[1]+p[2]*x)-f[g])/e[g]
    sol=least_squares(r,[0.12,1,0],x_scale="jac",xtol=1e-12,ftol=1e-12,gtol=1e-12); return sol.x[0]**2*1e6
for nm in ("optspec","stdspec"):
    dO=depth(o[nm],o["opterr" if nm=="optspec" else "stdvar"]**(1 if nm=="optspec" else .5)); dN=depth(n[nm],n["opterr" if nm=="optspec" else "stdvar"]**(1 if nm=="optspec" else .5))
    print(f"white-light depth (LD fixed 0.3,0.2; absolute meaningless) {nm}: old {dO:.1f} new {dN:.1f} delta {dN-dO:+.1f} ppm")
dm=o["medflux"]-n["medflux"]   # level subtracted per pixel (median frame), rows x columns
row=np.nanmedian(dm,axis=1); print("rows",o["y"][:3],"...","level removed (median frame, e-/s?) per row, median over columns; row index: value")
print(np.round(row,3).tolist())
print("column dependence of removed level at trace rows (cols blocks):")
yc=int(np.nanmedian(o["centroid_y"])); print("trace row centroid",np.nanmedian(o["centroid_y"]))
for lo,hi in ((0,300),(300,600),(600,900),(900,1200),(1200,1500),(1500,1694)):
    print(lo,hi,round(float(np.nanmedian(dm[:, lo:hi])),3), "median flux at trace rows", round(float(np.nanmedian(n['medflux'][max(yc-5,0):yc+5, lo:hi])),1))
sk=np.nanmedian(n["skylev"]-o["skylev"],axis=1); 
inn=np.flatnonzero(np.logical_not(kept)); print("sky level (new-old) median over columns: out-of-transit and in-transit samples", round(float(np.nanmedian(sk)),4))
# transit-time structure of sky change
ph=np.abs(tt-oro["t0"]-per*np.round((tt-oro["t0"])/per)); intr=ph<0.04; 
print("sky change in transit vs out (median over columns):",round(float(np.nanmedian(sk[intr&kept])),4),round(float(np.nanmedian(sk[(ph>0.08)&kept])),4))
