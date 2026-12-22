"""Order 2: every saved variant of our chain at the CRDS position against the ERS box and ATOCA; exoTEDRF's edge rule; wavelength shifts."""
exec(open("ord2.py").read().split('if __name__=="__main__":')[0])
import glob,os
w=D["box"][0]; idx=X.blocks(nt,20,1000,np.random.default_rng(3)); xx=np.arange(2048)
def s(a,b,kind="lin"): q=score(a,b,kind,"R100",idx); return "%+5.0f +- %3.0f (%+5.1f +- %.1f)"%(q[0],q[1].std(),q[2],q[3].std())
V=[]
for p in sorted(glob.glob("emul*/*/crds.fits")):
    with fits.open(p) as f: a=f[7].data.astype(float); a=a if a.shape[1]==2048 else a.T
    D[p[:-10]]=(w,a); V.append(p[:-10])
print("slope (mean) of variant minus: box linear | box quadratic | ATOCA linear | ATOCA quadratic"); [print("%-20s"%v,s(v,"box"),"|",s(v,"box","quad"),"|",s(v,"atoca"),"|",s(v,"atoca","quad"),flush=True) for v in V]
ref="emul7/paper_badpix"; print("variant minus stated recipe with fill"); [print("%-20s"%v,s(v,ref),"|",s(v,ref,"quad")) for v in V if v!=ref]
# edge rule
with fits.open("/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_0023.fits") as h: q=h[2].data; o=np.argsort(q["X"]); ty=np.interp(xx,q["X"][o].astype(float),q["Y"][o].astype(float),left=np.nan,right=np.nan)
y=np.arange(256)[:,None]; frac=np.nan_to_num(np.clip(np.minimum(y+.5,ty+12.5)-np.maximum(y-.5,ty-12.5),0,1))
def exo(t,wd):
    u,l=t+wd/2,t-wd/2; g=((y>=np.ceil(l))&(y<np.floor(u))).astype(float); g+=(y==np.floor(u))*(u%1)+(y==np.ceil(l))*(1-l%1); return np.nan_to_num(g)
ex=exo(ty,25); m=np.nan_to_num(np.load("deficit_in.npz")["m"]); 
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: E=np.nanmedian(np.r_[h["flux_order_2"][:180],h["flux_order_2"][410:]],0)
c=np.flatnonzero((w>=lo[0])&(w<hi[-1]))
for n,g in (("fractional",frac),("exoTEDRF rule",ex),("whole pixels floor",((y>=np.floor(ty-12.5))&(y<np.floor(ty+12.5)))*1.),("whole pixels round",((y>=np.round(ty-12.5))&(y<np.round(ty+12.5)))*1.)):
    r=E/(m*np.nan_to_num(g)).sum(0); r=r[c]/np.nanmedian(r[c]); print("edge rule %-20s ERS flux / box on their own frame: scatter about 1 column to column %.4f %%, 0.03 um means %s"%(n,100*1.4826*np.nanmedian(abs(r-1)),[round(float(100*np.nanmedian(r[(w[c]>=a)&(w[c]<a+.03)])-100),3) for a in np.arange(.63,.86,.03)]))
cube=np.load("emul7/paper/cube.npy",mmap_mode="r"); A=np.empty((nt,2048)); B=A.copy()
for i in range(nt): z=np.nan_to_num(np.array(cube[i])); A[i]=(z*frac).sum(0); B[i]=(z*ex).sum(0)
A[A==0]=np.nan; B[B==0]=np.nan; D["frac"]=(w,A); D["exo"]=(w,B)
for k in ("lin","quad"): print("edge rule",k,"exo - frac",s("exo","frac",k),"| exo - box",s("exo","box",k),"| frac - box",s("frac","box",k))
# half boxes: which side of the trace carries it
lohalf=np.nan_to_num(np.clip(np.minimum(y+.5,ty)-np.maximum(y-.5,ty-12.5),0,1)); C=np.empty((nt,2048))
for i in range(nt): C[i]=(np.nan_to_num(np.array(cube[i]))*lohalf).sum(0)
# wavelength shift of ours by whole columns
for sh in (-2,-1,1,2): D["shift"]=(w,np.roll(D["ours"][1],sh,1)); print("ours shifted by",sh,"columns:",s("shift","ours"),"|",s("shift","ours","quad"))
D["ownwl"]=(D["ours_owntrace"][0],D["ours"][1]); print("ours on our own wavelengths minus ours on theirs",s("ownwl","ours"),"|",s("ownwl","ours","quad"))
np.savez("ord2_half.npz",C=C,A=A)
