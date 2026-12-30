from gp5 import *
A=pickle.load(open(D_+'sim5.pkl','rb'));rng=np.random.default_rng(1);rm=lambda x:np.sqrt(np.mean(np.square(x)))
for t,(dts,J) in A.items():
    J=[j for j in J][:34 if t=='WASP-107b' else None];f=np.array([j['fk'] for j in J]);z=f[:,:,0]/f[:,:,1];e=f[:,:,1];w=np.array([j['w'] for j in J]);z=z-((z/e).sum(0)/(1/e**2).sum(0))/e
    b=[rm(z[rng.integers(0,len(J),len(J))]) for _ in range(2000)];s=w<7.5
    m=np.array([j['ours_red'][0]/j['ours'][1] for j in J])
    print(t,'n placements',len(dts),'factor %.2f +- %.2f (bins resampled)'%(rm(z),np.std(b)),'pre %.2f post %.2f'%(rm(z[:,dts<-.9]),rm(z[:,dts>.9]) if (dts>.9).any() else np.nan),'| <7.5 um %.2f >7.5 um %.2f'%(rm(z[s]),rm(z[np.logical_not(s)])),'| noise model <7.5 %.2f >7.5 %.2f'%(rm(m[s]),rm(m[np.logical_not(s)])))
from p import stat
q=pd.read_pickle(D_+'P107.pkl');v=load('WASP-107b');pub=pd.read_csv('/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv',index_col=0);P_=pub.iloc[[int(np.argmin(abs(pub.wave_low-a))) for a in v.lo]];dp=P_['rp/rs'].values**2*1e6;ep=P_['rp/rs'].values*(P_['rp/rs_err_low']+P_['rp/rs_err_hih']).values*1e6;w=.5*(v.lo+v.hi);e=(.5*(q.dlo+q.dhi)).values
def rng_(dd,ee,both):
    o=[]
    for f in np.arange(1,2.5,.01):
        s,r=stat(w,dd,ee*f,dp,ep*(f if both else 1));o.append(bool(np.median(abs(r))<.5 and np.mean(abs(r)>2)<.05 and .7<=np.median(ee*f/(ep*(f if both else 1)))<=1.4 and abs(s['nsig'])<=3))
    g=np.arange(1,2.5,.01)[o];return (round(g.min(),2),round(g.max(),2)) if len(g) else None
d=q.d.values
for lab,x,y in (('352 out',d[13],e[13]),('352 in, centre pixel used, optimal',20251.,58.),('352 in, centre used, box',20201.,66.),('352 in, as Stage 3',20074.,69.)):
    dd=d.copy();ee=e.copy();dd[13]=x;ee[13]=y;print(lab,'passes for ours x',rng_(dd,ee,False),' both x',rng_(dd,ee,True))
