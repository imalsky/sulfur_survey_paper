"""Fit, per 100-column group, what aperture (row offset, width) and what constant level under it return the ERS box spectrum from the ERS median frame."""
import numpy as np; from astropy.io import fits
D=np.load("deficit_in.npz"); m,b,E0,t0=D["m"],D["b"],D["E0"],D["their_trace"]; C=range(20,2020,100)
def box(im,c,w=25):
    y=np.arange(256)[:,None]; g=np.clip(np.minimum(y+.5,c+w/2)-np.maximum(y-.5,c-w/2),0,1); return np.nansum(np.nan_to_num(im)*g,0)
T={}
for v in ("0022","0023"):
    with fits.open(f"/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_{v}.fits") as h:
        for i,x in enumerate(h[1:]):
            X,Y=x.data["X"].astype(float),x.data["Y"].astype(float); s=np.argsort(X); y=np.interp(np.arange(2048),X[s],Y[s]); d=np.median(y-t0)
            print(v,"ext",i+1,{k:x.header[k] for k in x.header if k in("SPORDER","SUBARRAY","EXTVER","PADDING","OVERSAMP")},"median offset from their trace %.2f, by quarter"%d,[round(float(np.median((y-t0)[a:a+500])),2) for a in (20,520,1020,1520)])
            if abs(d)<8: T[f"{v} ext{i+1}"]=y
med=lambda r:np.array([np.nanmedian(r[i:i+100]) for i in C]); nr=lambda r:(med(r)/np.median(med(r)[8:])-1)*100
print("their trace       ",nr(E0/box(m,t0)).round(2))
for k,y in T.items():
    for w in (25,): print("%-18s"%k,nr(E0/box(m,y,w)).round(2))
for d in (-3,-2,-1,1,2,3): print("their trace %+d      "%d,nr(E0/box(m,t0+d)).round(2))
for w in (20,22,24,26): print("width %d          "%w,nr(E0/box(m,t0,w)).round(2))
k0=np.median(med(E0/box(m,t0))[10:]); e=(box(m,t0)-E0/k0)/25; print("missing level per pixel (their frame units)",med(e).round(3)); print("model background there         ",med(np.nanmedian(b,0)).round(3), "b/8?"); print("trace flux per pixel            ",med(box(m,t0)/25).round(1))
row=[np.nanmedian(m[225:250,i:i+100]) for i in C]; print("frame level rows 225-250",np.round(row,3))
