import numpy as np
from astropy.io import fits
from exc import hp, clipv
R="/scratch/imalsky/crds_cache/references/jwst/nircam/"
q=np.load("pp_HD189733b_F322W2.npz"); z=np.load("d_HD189733b_F322W2.npz"); x=q['x']; rows=q['rows']; s=hp(z['dep'],41)/np.median(z['dep'])*100; f=q['full']
def cc(a,b,k): 
    k=k&clipv(np.where(k,a,0))&clipv(np.where(k,b,0)); return np.corrcoef(a[k],b[k])[0,1]
print("saved vs mine by column offset",[ (o,round(cc(np.roll(f,o)[10:-10],s[10:-10],np.ones(len(s)-20,bool)),2)) for o in range(-4,5)])
co=fits.getdata(R+"jwst_nircam_linearity_0052.fits",'COEFFS'); lev=q['lev'];lev0=q['lev0']; Y=q['Y'];N=q['N'];M=q['M']
def ld(c,X): return sum(k*c[k]*X**(k-1) for k in range(1,7))
# response of (L3-L1) to a fractional signal change: sum X L'(X)
for name,c in (("as is",co),("flip x",co[:,:,::-1]),("flip y",co[:,::-1]),("both",co[:,::-1,::-1])):
  for dy in (-1,0,1):
    out=[]
    for dx in (-2,-1,0,1,2):
        cc_=np.nan_to_num(c[:,rows+dy][:,:,np.clip(x+dx,0,2047)]); a=(lev*ld(cc_,lev)-lev0*ld(cc_,lev0)); p=sum(cc_[k]*(lev**k-lev0**k) for k in range(7)); e=a/np.where(p==0,1,p); r=[]
        for i in range(6,12):
            h=hp(e[i],41)*100; k=np.isfinite(Y[i])&(abs(h)<8); r.append(cc(h,Y[i],k))
        out.append(round(np.mean(r),3))
    print(name,"dy",dy,"corr(pixel depth, coefficient response) for dx -2..2",out)
