"""With a linearity file as third argument (applied to the window end points). Raw group-difference cubes: win.py UNCALDIR OUT.npy ; array (int, window, row 180-329, col 0-71), DN per s, 10 (or ng-2) contiguous windows, last group dropped, first group kept. HD209: 4 integrations averaged."""
import sys,glob,json,numpy as np
from astropy.io import fits
C=fits.getdata(sys.argv[3],1)[:,528+180:528+330,:72].astype(np.float32)
fs=sorted(glob.glob(sys.argv[1]+"/*_04*mirimage_uncal.fits")) or sorted(glob.glob(sys.argv[1]+"/*mirimage_uncal.fits")); h=fits.getheader(fs[0]); ng=h["NGROUPS"]; G=min(10,ng-2); e=np.unique(np.round(np.linspace(0,ng-2,G+1)).astype(int)); out=[]; tt=[]; ramp=0; n=0
for f in fs:
    with fits.open(f,memmap=True,do_not_scale_image_data=True) as q:
        a=q["SCI"]; z=a.header.get("BZERO",0)
        for i in range(a.shape[0]):
            d=np.asarray(a.data[i][:,180:330,:72],np.float32)+z; x=d[e]; y=C[4]*np.ones_like(x)
            for j in (3,2,1,0): y=y*x+C[j]
            d=d.copy(); d[e]=y; out.append((np.diff(d[e],axis=0)/(np.diff(e)[:,None,None]*h["TGROUP"])).astype(np.float32)); ramp=ramp+d.astype(float); n+=1
        tt+=list(q["INT_TIMES"].data["int_mid_BJD_TDB"])
    print(f.split("/")[-1],len(out),flush=True)
o=np.array(out); t=np.array(tt)-2400000.5
if ng<10: k=len(o)//4*4; o=o[:k].reshape(-1,4,*o.shape[1:]).mean(1); t=t[:k].reshape(-1,4).mean(1)
np.save(sys.argv[2],o); np.savez(sys.argv[2].replace(".npy","_meta.npz"),edges=e,t=t,ramp=ramp/n,tg=h["TGROUP"],ng=ng); print("saved",o.shape,e)
