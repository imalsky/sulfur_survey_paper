"""Row spectra from the images. usage: mkrows.py EXT_NPZ OUT_NPZ [clean=1] [half=4]  (box centred on the time-mean cubic trace)
clean=1: cleaned cube of CASCADe-filtering; clean=0: only pixels flagged in the input are replaced (time median of the pixel)."""
import sys, numpy as np
ext,out=sys.argv[1:3]; kw=dict(a.split('=') for a in sys.argv[3:])
half=float(kw.get('half',4)); W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work'
d=np.load(ext); C=d['clean'].astype(float); Er=d['cerr'].astype(float); n,nr,nc=C.shape; cols=np.arange(nc)
med=np.median(C[200:],0)
# time-mean trace: centre of light in a 12 px window, iterated, then cubic over the ROI rows
rows=np.arange(140,392); c=np.full(nr,36.0)
for k in range(4):
    for r in rows:
        w=np.clip(6.5-np.abs(cols-c[r]),0,1); p=med[r]*w; c[r]=np.sum(p*cols)/np.sum(p)
    q=np.polynomial.polynomial.polyfit(rows,c[rows],3,w=np.sqrt(np.clip(med[rows].max(1),1,None))); c=np.polynomial.polynomial.polyval(np.arange(nr),q)
print('trace poly',q,'at 150,250,350,385',c[[150,250,350,385]].round(2))
box=np.array([np.clip(half+0.5-np.abs(cols-c[r]),0,1) for r in range(nr)])   # fractional edge pixels, as extract_1d
flux=np.einsum('irc,rc->ir',C,box); err=np.sqrt(np.einsum('irc,rc->ir',Er**2,box**2))
# movement and width of the trace per integration, blue rows (Dyrek: rows 286-382)
b=np.arange(286,383); g=np.arange(-7,8)
prof=np.zeros((n,len(g)))
for r in b:
    for j,s in enumerate(g):
        x=c[r]+s; i0=int(np.floor(x)); f=x-i0; prof[:,j]+=(1-f)*C[:,r,i0]+f*C[:,r,i0+1]
from scipy.optimize import curve_fit
G=lambda x,a,m,s,z:a*np.exp(-.5*((x-m)/s)**2)+z
par=np.array([curve_fit(G,g,p/p.max(),p0=(1,0,1.1,0))[0] for p in prof]); pos=par[:,1]; fw=2.3548*np.abs(par[:,2])
print('pos rms',pos.std(),'fwhm med',np.median(fw),'rms',fw.std(),'first 5',fw[:5])
m=np.load(f'{W}/wavemaps.npz')
np.savez(out,flux=flux,err=err,dq=np.zeros(flux.shape,int)|(np.isfinite(flux)==0)|(flux==0),t=d['t'],pos=pos,fwhm=fw,wave0006=m['w0006'][:,36],wave0009=m['w0009'][:,36],trace=c,box=half)
wl=flux[:,143:385].sum(1); print('white, first bins of 30 rel. to 100-200:',(wl[:240].reshape(8,30).mean(1)/np.median(wl[100:200])).round(5))
