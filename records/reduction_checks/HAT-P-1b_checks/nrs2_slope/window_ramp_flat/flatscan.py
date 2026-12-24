"""HAT-P-1b NRS2 with the flat field: the flat leaves only the rows lit by the slit, so the background comes from few rows beside the trace.
Box of half-width 3; background = column median of the valid pixels further than EX rows from the trace (and nearer than FAR); usage: flatscan.py DIR OUT NP"""
import sys,glob,h5py,numpy as np,pandas as pd
from multiprocessing import Pool
from astropy.io import fits
from scipy.ndimage import median_filter
sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope")
import fitlib as fl
S2,OUT,NP=sys.argv[1],sys.argv[2],int(sys.argv[3]); X0,X1,Y0,Y1=5,2040,1,31
sci,dq=[],[]
for f in sorted(glob.glob(f"{S2}/*calints.fits")):
    with fits.open(f,memmap=False) as h: sci.append(h["SCI"].data[:,Y0:Y1,X0:X1].astype(float)); dq.append(h["DQ"].data[:,Y0:Y1,X0:X1])
sci=np.concatenate(sci); sci/=np.nanmax(np.nanmedian(sci[::20],0)); good=((np.concatenate(dq)&1)==0)&np.isfinite(sci); lc=fl.load()
with h5py.File(glob.glob(fl.TOP+"/nrs2/Stage3/S3_2026-12-18*/ap4_bg8/*SpecData.h5")[0]) as h: wave=h["wave_1d"][:].astype(float)
n,ny,nx=sci.shape; rows=np.arange(ny,dtype=float)[:,None]; cols=np.arange(nx)
with fits.open(sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/cause_hunt/hp1b/ctrl/Stage2_noflat/S2_*/*calints.fits"))[1],memmap=False) as h: med=np.nanmedian(np.where((h["DQ"].data[::3,Y0:Y1,X0:X1]&1)==0,h["SCI"].data[::3,Y0:Y1,X0:X1],np.nan),0).astype(float)
pk=np.nanargmax(np.nan_to_num(med,nan=-np.inf),0); mm=np.where(np.abs(rows-pk)<=3,np.clip(np.nan_to_num(med),0,None),0); fx=mm.sum(0); cen=(mm*rows).sum(0)/fx; ok=fx>np.percentile(fx,20)
yc=np.polyval(np.polyfit(cols[ok],cen[ok],4,w=np.sqrt(fx[ok])),cols); D0=rows-yc; lit=good.mean(0)>.5
low=np.array([D0[lit[:,i],i].min() if lit[:,i].any() else np.nan for i in cols]); high=np.array([D0[lit[:,i],i].max() if lit[:,i].any() else np.nan for i in cols])
print("valid rows below / above the trace, median per quarter:",[(round(np.nanmedian(a),1),round(np.nanmedian(b),1)) for a,b in zip(np.array_split(low,4),np.array_split(high,4))])
for ex in (3.5,4,5,6,8): print("  columns with no background pixel beyond",ex,":",int(((np.abs(D0)>ex)&lit).sum(0).__eq__(0).sum()))
w0=np.clip(np.minimum(rows+.5,yc+3.5)-np.maximum(rows-.5,yc-3.5),0,1)
MODES={"none":None}; MODES.update({f"ex{ex}":np.abs(D0)>ex for ex in (3.5,4,5,6,7,8)})
def one(mode):
    m=MODES[mode]; q=sci.copy()
    if m is not None:
        for i in range(n): q[i]-=np.nan_to_num(np.nanmedian(np.where(m&good[i],sci[i],np.nan),0))
    p=np.clip(np.nan_to_num(np.nanmedian(np.where(good,q,np.nan),0)),0,None); pw=(p*w0).sum(0); out=np.empty((n,nx))
    for i in range(n): g=good[i]; out[i]=np.where(g,q[i]*w0,0).sum(0)*pw/(p*w0*g).sum(0)
    z=median_filter(out,(11,1)); r=out-z; s=1.4826*np.nanmedian(np.abs(r),0); out[np.abs(r)>6*s]=np.nan; out=np.where(np.isfinite(out),out,z)
    mad=1e6*np.nanmedian(np.abs(np.diff(out,axis=0)),0)/np.nanmedian(out,0); good_col=mad<5*np.nanmedian(mad); return np.where(good_col,out,np.nan),np.nanmedian(mad)
lo,hi=lc["wave_low"],lc["wave_hi"]; S={}
for m in MODES: S[m],x=one(m); print(f"  {m}: column MAD {x:.0f} ppm, columns kept {np.isfinite(S[m][0]).sum()}",flush=True)
def fit(a):
    key,ch=a; m=(wave>=lo[max(ch,0)])&(wave<hi[ch]); u=lc["ld_quad"][ch] if ch>=0 else np.ravel(lc["ld_quad_white"])[:2]
    f=np.nansum(S[key][:,m]/1.,1); f/=np.median(f); e=np.full(n,np.std(np.diff(f))/2**.5); v=fl.Fitter({"t":lc["t"],"flux":f[None],"err":e[None]},0,u).fit(); return 3,0,key,ch,v["rp"]**2*1e6,2*v["rp"]*v["rp_err"]*1e6
with Pool(NP) as p: R=p.map(fit,[(k,c) for k in S for c in range(-1,len(lo))],chunksize=8)
pd.DataFrame(R,columns=["hw","dy","kind","ch","d","e"]).to_csv(OUT,index=False)
