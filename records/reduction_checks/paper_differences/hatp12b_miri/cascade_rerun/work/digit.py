"""Digitise the slit (blue) and slitless (orange) spectra of arXiv:2608.04110 Fig. 4 (their source PNG): the centre row of each horizontal bar."""
import numpy as np, sys
sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import matplotlib.image as mi, score as S
a=(mi.imread(S.W+'/dl/src/slit/Figures/slit_slitless_joint_spectra.png')[:,:,:3]*255).astype(int)
dark=a.sum(2)<120
# tick rows and columns on the axes frame: longest dark runs
rows=np.flatnonzero(dark[:,368:378].all(1)); cols=np.flatnonzero(dark[815:823,:].all(0)); print('y ticks',rows,'x ticks',cols)
def col(c,tol=60): return np.abs(a-np.array(c)).sum(2)<tol
g=lambda v:np.array([x.mean() for x in np.split(v,np.flatnonzero(np.diff(v)>2)+1)])
yt=g(rows); xt=g(cols); yt=[y for y in yt if 80<y<815]; xt=[x for x in xt if 380<x<1690]; print(yt,xt)
py=np.polyfit(yt,[20000,19000,18000,17000][:len(yt)],1); px=np.polyfit([6,8,10],xt,1); print(py,px)
T=np.genfromtxt(S.P.replace('Heinke','TEATRO'),delimiter=',',skip_header=1)
out=[]
for r in T:
    x0,x1,x2=[np.polyval(px,v) for v in (r[2],r[1],r[3])]; L=[r[1],r[2],r[3]]
    for c in((30,144,255),(255,165,0)):
        m=col(c); win=np.r_[int(x0+3):int(x1-9),int(x1+10):int(x2-2)]; n=m[72:(565 if x1<735 else 820),:][:,win].sum(1); j=72+int(np.argmax(n)); k=np.flatnonzero(n>=.7*n.max())+72; k=k[abs(k-j)<5]
        v=np.flatnonzero(m[72:(565 if x1<735 else 822),int(round(x1))-1:int(round(x1))+2].any(1))+72
        L+=[np.polyval(py,k.mean()),n.max()/len(win),max(v.max()-k.mean(),k.mean()-v.min())*-py[0] if len(v) else np.nan]
    out.append(L)
o=np.array(out); np.set_printoptions(linewidth=200,suppress=True); print(o.round(2)); np.savetxt(S.W+'/work/slit_fig4.csv',o,delimiter=',',header='wave,lo,hi,slit_ppm,slit_bar_seen,slit_halfbar,slitless_ppm,slitless_bar_seen,slitless_halfbar',fmt='%.4f')
