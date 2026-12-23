"""Slit visit with the sky level taken from its own blank-sky exposure (under the trace columns, constant in time)."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,score as S,fast as f,slit_fit as sf
from lev import lev
W=sf.W; d=np.load(W+'/slit_img.npz'); w=d['wave']; t=d['t']; T0=float(np.load(W+'/slit_bins.npz')['T0']); on=np.load(W+'/slit_blank_on.npy'); ex=(d['pos'],d['wid'])
for half in('4.5','2.5'):
    F=d['f'+half]-on*d['n'+half]; F,_=sf.clean(F); k=np.array([f.weights(w[8:395],x-.1,x+.1) for x in S.pw]); Y=F[:,8:395]@k.T
    for cut,m in((50,'ramp'),(200,'ramp'),(300,'ramp'),(300,'quad'),(400,'quad'),(400,'lin')):
        s=sf.spec(Y.T,t,27.75,T0,cut,m,S.pw,extra=ex); np.save(f'{W}/slitspec_{half}_blank_{cut}_{m}.npy',s); l,sl,es=lev(S.pw,s[:,0],s[:,1]); print(half,cut,m,'5.2-7 %.0f+-%.0f  7-9 %.0f+-%.0f  9-10 %.0f+-%.0f'%(*l[0],*l[1],*l[2]),'slope %.0f+-%.0f'%(sl,es))
