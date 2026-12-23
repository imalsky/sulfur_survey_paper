"""Is the slow row noise steady in time? Allan variance of neighbour rows' difference signal against time since the exposure began, untrimmed"""
from lib import *
from scipy.ndimage import median_filter
T='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
trim={'WASP-107b':1630,'WASP-80b':3816,'WASP-39b':144,'HD209458b':12724,'HAT-P-12b':144}
for v in VIS:
    f=h5py.File(glob.glob(T+v+'_MIRI_LRS/mirimage/Stage3/S3_*/ap*/*SpecData.h5')[0]); t=f['time'][:].astype(float); h=(t-t[0])*24; w=f['wave_1d'][:]; x=f['x'][:]; g=np.where((w>=5)&(w<7.5)&(x!=352))[0]; g=g[np.argsort(x[g])]
    F=np.log(np.where(f['optmask'][:][:,g]!=0,np.nan,f['optspec'][:][:,g].astype(float))); med=np.nanmedian(F,0); F=np.where(np.isfinite(F),F,med); mm=median_filter(F,(21,1),mode='nearest'); s=1.4826*np.median(abs(np.diff(F,axis=0)),0)/2**.5; F=np.where(abs(F-mm)>5*s,mm,F)
    com=F.mean(1,keepdims=True); F=F-com   # transit, star and common drift out
    dt=np.median(np.diff(h)); print('==',v,'fit starts at %.2f h'%(trim[v]/3600))
    for tau in (.1,.25):
        m=max(1,int(round(tau/dt))); n=len(h)//m; B=F[:n*m].reshape(n,m,-1).mean(1); d=np.diff(B,axis=0); tb=h[:n*m].reshape(n,m).mean(1)[:-1]+tau/2
        W=np.std(np.diff(F,axis=0),axis=0)**2/2/m; e=np.linspace(0,h[-1],9); 
        dd=d-0
        r=[]; lag=[]
        for a,b in zip(e[:-1],e[1:]):
            k=(tb>=a)&(tb<b); y=dd[k]; y=y; A=(y**2).mean(0)/2-W; r.append(np.sqrt(max(np.median(A),0))*1e6); lag.append((np.mean([ (y[:,i]*y[:,i+1]).mean()/2 for i in range(y.shape[1]-1)]))/np.mean(A))
        ne=np.sqrt(2/(k.sum()*len(g)))*np.median(W)/2/np.sqrt(np.median(W))*1e6
        print('  Allan dev ppm at %.2f h by eighth of the exposure (edges h %s)'%(tau,e.round(1)),np.array(r).round(0),'lag-1 ratio',np.array(lag))
