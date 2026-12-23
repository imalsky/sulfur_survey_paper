"""Step chain, published CASCADe -> ours, scored with the pass bar's formula in the published bins (map 0009), our production errors throughout."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,score as S
W=S.W+'/work'; x,o,eo,p,ep=np.load(W+'/passbar_published.npy'); s=S.sel
def bar(o,eo,p,ep,x):
    sg=np.hypot(eo,ep); w=1/sg**2; off=np.sum(w*(o-p))/w.sum(); d=o-off-p; r=d/sg; c,cov=np.polyfit(x-x.mean(),d,1,w=1/sg,cov='unscaled'); l=np.polyval(c,x-x.mean()); ch=np.sum(((d-l)/sg)**2)/(len(x)-2); es=np.sqrt(cov[0,0]*ch)
    return off,np.median(abs(r)),int((abs(r)>2).sum()),c[0],es,r[0],r[1],r[24],d-l
C=lambda t:S.load(t)[0][s]; V=lambda f:np.load(f'{W}/res/{f}.npy')[s,0]
L=[('real CASCADe F1',C('F1_0009')),('real CASCADe F2',C('F2_0009')),('real CASCADe F3',C('F3_0009')),('real CASCADe order 1 cut 6',C('F1cut6')),('F2, our ramp for the regression',V('V1_rows_A_ramp6_1')),(' + sky left under trace removed',V('V1_rows_Asky_ramp6_1')),(' + optimal extraction (ours, LSQ)',o),
('alt: F2 + sky removed',C('F2sky')),('alt: F2 rows, linear cut 194',V('V1_rows_A_lin194_1')),('alt: linear cut 194 + sky',V('V1_rows_Asky_lin194_1'))]
for n,q in L:
    b=bar(q,eo,p,ep,x); print('%-36s offset %5.0f median %.2f >2s %d slope %5.0f +- %2.0f (%.1f) | 5.1 %4.1f 5.3 %4.1f 9.9 %4.1f sigma | off the line 5.1 %5.0f 5.3 %5.0f 9.9 %5.0f'%(n,*b[:5],abs(b[3])/b[4],*b[5:8],b[8][0],b[8][1],b[8][24]))
