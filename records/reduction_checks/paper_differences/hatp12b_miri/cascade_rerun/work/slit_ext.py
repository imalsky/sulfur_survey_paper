"""Slit visit: row spectra from the cut-outs. box 9 px (half 4.5) and 5 px about the trace; sky = median of cols 11-18 px from the trace on both sides, per integration and row,
smoothed over 9 rows; writes slit_img.npz with raw (no sky) and sky series, position, width."""
import numpy as np
from scipy.ndimage import median_filter
X='/scratch/imalsky/h12_cascade/slit/'; W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/'
C=np.load(X+'crop.npy').astype('f4'); n,nr,nc=C.shape; print(C.shape,np.isnan(C).mean()); cols=np.arange(nc)
med=np.nanmedian(C[::7],0); rows=np.arange(100,390)
badp=np.isnan(C).mean(0)>.3; print('dead pixels near trace',[(int(r),int(c)+285) for r,c in zip(*np.where(badp)) if 100<=r<390 and 30<=c<50])
# time cleaning per pixel (running median, 5 sigma)
for r in range(100,392):
    q=C[:,r]; m=median_filter(np.where(np.isfinite(q),q,med[r]),size=(21,1),mode='nearest'); d=q-m; s=1.4826*np.nanmedian(abs(d),0); b=np.logical_not(abs(d)<5*s); q[b]=m[b]; C[:,r]=q
    if r in(150,250,350,380): print('row',r,'replaced fraction trace cols',b[:,36:44].mean().round(4))
fill=np.nan_to_num(med,nan=0.); c=np.full(nr,39.5)
for k in range(4):
    for r in rows:
        w=np.clip(3.5-np.abs(cols-c[r]),0,1); p=fill[r]*w; c[r]=np.sum(p*cols)/np.sum(p)
    p=np.polyfit(rows,c[rows],3); c=np.polyval(p,np.arange(nr))
print('trace col',c[[100,200,300,385]]+285)
med=np.nanmedian(C[::7],0)
for r,cc in zip(*np.where(badp)):   # dead pixels: neighbours along the row scaled -> linear interpolation in the column direction
    if 100<=r<391: 
        up=[a for a in(r-1,r-2,r+1,r+2) if 0<=a<nr and np.logical_not(badp[a,cc])][:2]; C[:,r,cc]=np.mean([C[:,a,cc] for a in up],0) if up else 0
out={}
for half in(2.5,4.5):
    box=np.array([np.clip(half+.5-np.abs(cols-c[r]),0,1) for r in range(nr)]); out['f%g'%half]=np.einsum('irc,rc->ir',np.nan_to_num(C),box); out['n%g'%half]=box.sum(1)
def side(lo,hi):
    S=np.full((n,nr),np.nan)
    for r in range(95,392):
        j=np.r_[int(round(c[r]))-hi:int(round(c[r]))-lo+1,int(round(c[r]))+lo:int(round(c[r]))+hi+1]; j=j[(j>=19)&(j<=60)]; S[:,r]=np.nanmean(C[:,r][:,j],1)
    return S
out['sky']=side(11,18); out['sky2']=side(14,19)
b=np.arange(286,383); k=np.arange(33,47); pr=np.nansum(C[:,b][:,:,k],1); pr=pr-pr.min(1)[:,None]; m=(pr*k).sum(1)/pr.sum(1); out['pos']=m; out['wid']=np.sqrt((pr*(k-m[:,None])**2).sum(1)/pr.sum(1))
s=np.load(W+'slit_rows.npz'); w=np.full(nr,np.nan); w[8:395]=s['wave']; out['wave']=w; out['t']=s['t']; out['trace']=c+285
np.savez(W+'slit_img.npz',**out)
for r in(120,170,200,230,260,300,340,380): print(r,round(w[r],2),'flux9 %.1f sky/pix %.2f far %.2f -> sky share of 9 px box %.3f, std/int %.4f'%(np.median(out['f4.5'][:,r]),np.median(out['sky'][:,r]),np.median(out['sky2'][:,r]),9*np.median(out['sky'][:,r])/np.median(out['f4.5'][:,r]),np.std(np.diff(out['f4.5'][:,r]))/1.414/np.median(out['f4.5'][:,r])))
