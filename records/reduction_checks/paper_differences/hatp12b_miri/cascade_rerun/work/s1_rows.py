"""Row spectra (one recipe: side-column sky, time cleaning, 8 px box on one fixed trace) of the ramp-fit variants of s1.py, and of the MAST rates (M)."""
import numpy as np,glob
from astropy.io import fits
from scipy.ndimage import median_filter
from multiprocessing import Pool
X='/scratch/imalsky/h12_cascade/'; W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/'
base=np.load(W+'rows_A.npz'); c=base['trace']; cols=np.arange(72); box=np.array([np.clip(4.5-abs(cols-c[r]),0,1) for r in range(416)])
fs=sorted(glob.glob(X+'rate/*rateints.fits')); DQ=np.zeros((416,72),bool)
for f in fs[:1]:
    with fits.open(f,memmap=False) as h: DQ=((h['DQ'].data&1)>0).mean(0)>.5
def rows(v):
    if v=='M': C=np.concatenate([fits.getdata(f,'SCI').astype('f4') for f in fs])
    else: C=np.array(np.load(X+'s1_rates.npy',mmap_mode='r')[:,'ABCDE'.index(v)])
    C[:,DQ]=np.nan; s=np.nanmedian(np.concatenate([C[:,:,12:20],C[:,:,52:60]],2),2); C-=s[:,:,None]; med=np.nanmedian(C,0); C0=np.nan_to_num(C[:,:,28:45])
    for r in range(110,396):
        a=slice(int(c[r])-8,int(c[r])+10); q=C[:,r,a]; m=median_filter(np.where(np.isfinite(q),q,np.nan_to_num(med[r,a])),size=(15,1),mode='nearest'); d=q-m; sg=1.4826*np.nanmedian(abs(d),0); b=np.logical_not(abs(d)<5*sg); q[b]=m[b]; C[:,r,a]=q
    for r,k in zip(*np.where(DQ)):
        if 110<=r<396 and abs(k-c[r])<8: C[:,r,k]=.5*(np.nan_to_num(C[:,r-1,k])+np.nan_to_num(C[:,r+1,k]))
    F=np.einsum('irc,rc->ir',np.nan_to_num(C),box); g=1.4826*np.median(abs(np.diff(F,axis=0)),0)/1.414; g[g<=0]=1
    np.savez(W+f'rows_s{v}.npz',flux=F,err=np.broadcast_to(g,F.shape).copy(),dq=np.zeros(F.shape,int),t=base['t'],pos=base['pos'],fwhm=base['fwhm'],wave0006=base['wave0006'],wave0009=np.where((np.arange(416)>=110)&(np.arange(416)<395),base['wave0009'],np.nan),trace=c)
    y=F[:,143:385].sum(1); return v,(F[:,[380,350,300,250,200]].mean(0)).round(1),(np.array([x.mean() for x in np.array_split(y,16)])/y[-300:].mean()).round(5)[:8],[round(float(np.std(np.diff(F[:,r]))/1.414/F[:,r].mean()),5) for r in(385,380,370,350,300,250)]
if __name__=='__main__':
    with Pool(4) as p:
        for o in p.imap(rows,'MABCDE'): print(*o,flush=True)
