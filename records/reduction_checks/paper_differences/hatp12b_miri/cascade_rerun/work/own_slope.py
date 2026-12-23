"""Own slope (ppm/um) of every spectrum over 5.2-10 um and 5-10 um, weighted line; slit = arXiv:2608.04110 digitised."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,score as S
P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/'
def rd(f): t=np.genfromtxt(f,delimiter=',',skip_header=1); return t[:,1],t[:,4]**2*1e6,2*t[:,4]*t[:,5:7].mean(1)*1e6
z=np.genfromtxt(S.W+'/work/slit_fig4.csv',delimiter=',')
ep=np.interp(z[:,0],[4.6,5.5,7,8,9,10,10.5],[200,165,190,250,320,330,430])   # slit error read off the figure
H=P+'inhouse_reductions/HAT-P-12b_MIRI_LRS/'
D={'slit (independent visit)':(z[:,0],z[:,3],ep),'slitless, same paper':(z[:,0],z[:,6],np.where(z[:,8]>100,z[:,8],200.)),'CASCADe published':(S.pw,S.pub,S.perr),'TEATRO published':rd(S.P.replace('Heinke','TEATRO')),
'ours now':rd(H+'spectrum/MIRI_LRS_MIRIMAGE_R100.csv'),'ours before sky':rd(H+'superseded_20261222_2040/spectrum/MIRI_LRS_MIRIMAGE_R100.csv')}
for t in('F1_0009','F2_0009','F1cut6','F2h3'):
    d,e,_,_=S.load(t); D['real CASCADe '+t]=(S.pw,d,e)
for k,(x,y,e) in D.items():
    s=''
    for lo in(5.2,5.0):
        g=(x>lo)&(x<10)&np.isfinite(y)&(e>0); c,sd,r=S.fit(x[g],y[g],e[g],1); s+=' %7.0f +- %3.0f (chi2 %5.1f/%2d) mid %6.0f |'%(c[0],sd[0],np.sum((r/e[g])**2),g.sum()-2,c[1])
    print('%-26s'%k,s)
