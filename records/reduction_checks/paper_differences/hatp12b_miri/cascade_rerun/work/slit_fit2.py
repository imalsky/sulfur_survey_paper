"""Slit visit from our own cut-outs: depth spectra with and without the sky, by start-of-visit model."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,score as S,fast as f,slit_fit as sf
from scipy.ndimage import uniform_filter1d
d=np.load(sf.W+'/slit_img.npz'); w=d['wave']; t=d['t']; T0=float(np.load(sf.W+'/slit_bins.npz')['T0']); ws=S.pw
def lc(half,sky):
    F=d['f%s'%half].copy()
    if sky:
        s=np.median(d[sky],0) if sky=='x' else d[sky]; s=uniform_filter1d(np.nan_to_num(s),9,axis=1); F=F-s*d['n%s'%half]
    F,_=sf.clean(F); k=np.array([f.weights(np.where(np.isfinite(w),w,0)[8:395],x-.1,x+.1) for x in ws]); return (F[:,8:395]@k.T).T
if __name__=='__main__':
    ex=(d['pos'],d['wid'])
    print('white rms / best');
    for half in('4.5','2.5'):
        for sky in(None,'sky','sky2'):
            Y=lc(half,sky)
            for cut,m in((50,'ramp'),(200,'ramp'),(300,'ramp'),(300,'quad'),(400,'quad'),(400,'lin')):
                s=sf.spec(Y,t,27.75,T0,cut,m,ws,extra=ex); a=sf.own(s,ws); g=(ws>9)&(ws<10); h=(ws>5.2)&(ws<7)
                print('half %s sky %-5s cut %3d %-4s own slope %5.0f +- %3.0f depth(7.5) %6.0f +- %3.0f chi2/dof %.2f | 5.2-7: %6.0f 9-10: %6.0f | err %3.0f %3.0f'%(half,sky,cut,m,*a,np.average(s[h,0],weights=s[h,1]**-2),np.average(s[g,0],weights=s[g,1]**-2),np.median(s[h,1]),np.median(s[g,1])),flush=True)
                np.save(sf.W+f'/slitspec_{half}_{sky}_{cut}_{m}.npy',s)
