import sys,glob,numpy as np,h5py
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L
for V in sys.argv[1:]:
    top=L.topdir(V); d=sorted(glob.glob(f"{top}/nrcalong/Stage3/S3_*"))[-1]
    h=h5py.File(glob.glob(d+"/*/*SpecData.h5")[0],"r"); x=h["x"][:]; w=h["wave_1d"][:]; m=h["medflux"][:]; y=h["y"][:]
    yc=np.nanmedian(h["centroid_y"][:]); tr=(np.abs(y-yc)<=6)
    col=np.nansum(m[tr],axis=0); bg=np.nanmedian(m[(np.abs(y-yc)>=15)],axis=0)
    n=len(x); b=lambda a,c:float(np.nanmean(col[a:c]))
    print(f"{V:18s} x {x[0]:.0f}-{x[-1]:.0f} wave {w[0]:.3f}-{w[-1]:.3f}; trace sum (13 rows) peak {np.nanmax(col):.0f}; at last 100/200-100/300-200 cols: {b(n-100,n):.0f} {b(n-200,n-100):.0f} {b(n-300,n-200):.0f}  -> ratio last100/peak {b(n-100,n)/np.nanmax(col):.2f}; per-pixel at trace centre last 100 cols {float(np.nanmean(m[int(np.argmin(abs(y-yc))),n-100:])):.0f} e/s")
