"""Visit 1281, parametric regressions on the CASCADe-extracted rows (8 px box): sky left / removed, model; against the published depths."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,score as S,fast as f,slit_fit as sf
from lev import lev
W=sf.W; z=np.load(W+'/res/F1_0009.npz'); o=np.argsort(z['ldw']); LW,LD=z['ldw'][o],z['ld'][o]; sf.ldc=lambda w:(np.interp(w,LW,LD[:,0]),np.interp(w,LW,LD[:,1]))
for rows in('rows_A','rows_Asky'):
    d=np.load(f'{W}/{rows}.npz'); k=np.isfinite(d['wave0009'])&(d['flux'].min(0)>0); w=d['wave0009'][k]; Y=np.array([d['flux'][:,k]@f.weights(w,x-.1,x+.1) for x in S.pw]); t=d['t']
    for m,c,ex in(('ramp',6,0),('ramp',6,1),('ramp',50,1),('lin',194,1),('lin',120,1),('lin',250,1),('quad',194,1),('quad',120,1),('lin',194,0)):
        s=sf.spec(Y,t,24.15,60102.5957120,c,m,S.pw,extra=(d['pos'],d['fwhm']) if ex else ()); np.save(f'{W}/res/V1_{rows}_{m}{c}_{ex}.npy',s)
        q=S.score(s[:,0]); l,sl,es=lev(S.pw,s[:,0],s[:,1]); print('%-9s %-4s cut %3d posfw %d | vs pub: slope %5.0f med %5.0f rms_line %4.0f  q5.1 %5.0f q5.3 %5.0f q9.9 %5.0f | own 5.2-7 %.0f 7-9 %.0f 9-10 %.0f+-%.0f'%(rows,m,c,ex,q['slope'],q['med'],q['rmsl'],q['q'][0],q['q'][1],q['q'][24],l[0][0],l[1][0],*l[2]))
