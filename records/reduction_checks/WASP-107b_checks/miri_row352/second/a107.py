import sys; sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check')
from r107 import *
from e import post
import pickle
v=load('WASP-107b');q=post(R+'WASP-107b_MIRI_LRS',None,'mirimage',var='pub');q.to_pickle('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check/P107.pkl')
tt=v.tm[v.use];rp0=v.o['rp'];d0=rp0**2
rows=[]
def go(y,ld):
    y=y[v.use];k=clip(y);T,D=shape(v,tt[k],ld);y=y[k]/np.median(y[k][-1000:]);o=fit(tt[k],y,T,D);return (d0+o['d'])*1e6,o['e']*1e6,o['r1'],o['s']*1e6
for i in range(len(v.lo)):
    a=v.rows[i][np.logical_not(v.m4.all(0)[v.rows[i]])];m=v.lcm[i];yl=v.lc[i].copy();yl[m]=np.nan;yl=np.where(np.isnan(yl),pd.Series(yl).rolling(41,center=True,min_periods=1).median(),yl)
    A=go(yl,v.ld[i]);B=go(bincurve(v,a),v.ld[i]);r=dict(w=.5*(v.lo[i]+v.hi[i]),mc=q.d[i],mce=.5*(q.dlo[i]+q.dhi[i]),lc=A[0],lce=A[1],sum=B[0],sume=B[1],r1=A[2],mc_r1=q.r1[i])
    if 352 in v.x[v.rows[i]]: C=go(bincurve(v,v.rows[i]),v.ld[i]);r.update(with352=C[0],with352e=C[1])
    rows.append(r)
print(pd.DataFrame(rows).round(1).to_string())
print('--- single rows');S=[]
for r in range(340,362):
    j=int(np.flatnonzero(v.x==r)[0]);ld=v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-v.w[j])))];z=go(bincurve(v,[j]),ld);S.append((r,round(v.w[j],4),*[round(float(c),1) for c in z],int(v.m3[:,j].sum()),float(np.nanmedian(v.f[:,j]))))
print(pd.DataFrame(S,columns='row w depth err r1 rms nmask flux'.split()).to_string())
