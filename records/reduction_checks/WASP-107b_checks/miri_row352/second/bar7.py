from sim5 import *
from p import stat
ALL=pickle.load(open(D_+'sim5.pkl','rb'));q=pd.read_pickle(D_+'P107.pkl')
RR='/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv';pub=pd.read_csv(RR,index_col=0)
v=load('WASP-107b');ix=[int(np.argmin(abs(pub.wave_low-a))) for a in v.lo];P=pub.iloc[ix];assert np.abs(P.wave_low.values-v.lo).max()<1e-5 and np.abs(P.wave_hig.values-v.hi).max()<1e-5
dp=P['rp/rs'].values**2*1e6;ep=P['rp/rs'].values*(P['rp/rs_err_low']+P['rp/rs_err_hih']).values*1e6;w=.5*(v.lo+v.hi);d=q.d.values.copy();e=(.5*(q.dlo+q.dhi)).values.copy()
J=ALL['WASP-107b'][1];b=13;d352=d.copy();e352=e.copy();lsq=[20587.6,20072.1];d352[b]=d[b]+(lsq[1]-lsq[0]);e352[b]=69.1
def show(n,d,e,ep=ep):
    s,r=stat(w,d,e,dp,ep);f2=np.mean(abs(r)>2);med=np.median(abs(r));ra=np.median(e/ep);sl=abs(s['nsig']);ok=[med<.5,f2<.05,.7<=ra<=1.4,sl<=3]
    print('%-46s off %+.0f | med %.3f %s | >2sig %d/34 %.3f %s | ratio %.2f %s | slope %.2f %s | %s | bin6.90 %+.2f | chi2/N %.2f'%(n,s['off'],med,ok[0],(abs(r)>2).sum(),f2,ok[1],ra,ok[2],sl,ok[3],'PASS' if all(ok) else 'FAIL',r[b],np.mean(r**2)),'worst',[(round(w[k],2),round(float(r[k]),2)) for k in np.argsort(-abs(r))[:4]])
    return r
k=np.full(34,1.83);k[b]=1.88
show('as shipped',d,e);show('row 352 in only',d352,e352);show('ours x1.83/1.88',d,e*k);show('both widened x1.83/1.88',d,e*k,ep*k);show('352 in + ours x1.83',d352,e352*1.83);show('352 in + both',d352,e352*1.83,ep*1.83)
for f in (1.5,1.6,1.69,1.9): show('ours x%.2f'%f,d,e*f)
for f in (1.05,1.1,1.2,1.3,1.4,1.5,1.6): show('both x%.2f'%f,d,e*f,ep*f)
for f in (1.05,1.1,1.2,1.3,1.4,1.5,1.7): show('352 in, ours x%.2f'%f,d352,e352*f)
red=np.array([j['ours_red'][0]/j['ours'][1] for j in J[:34]]);show('ours x per-bin noise model',d,e*np.maximum(red,1))
dy=np.array([j['dyrek'] for j in J[:34]]);dyr=np.array([j['dyrek_red'][0] for j in J[:34]]);print('formal err ratios: my Dyrek-type fit / published median %.2f; my own model/published %.2f; Dyrek-type with drift/published %.2f'%(np.median(dy[:,1]/ep),np.median(e/ep),np.median(dyr/ep)))
dy2=dy.copy();dy2[b]=J[34]['dyrek'];show('my Dyrek-type fit, no 352',dy[:,0],dy[:,1]);show('my Dyrek-type fit, 352 in',dy2[:,0],dy2[:,1])
qd=np.array([j['quad'] for j in J[:34]]);qd2=qd.copy();qd2[b]=J[34]['quad'];show('quadratic, fixed LD, no 352',qd[:,0],e);show('quadratic, fixed LD, 352 in',qd2[:,0],e352)
for n,x in (('ours',d352),('quad',qd2[:,0]),('dyrek-type',dy2[:,0])): r=x-dp;r-=np.average(r,weights=1/ep**2);print(n,'minus published rms %.0f ppm'%r.std())
print('corr of (pub-ours) with (dyrek-type - ours), 352 in both:',np.corrcoef(dp-d352,dy2[:,0]-d352)[0,1],'quad',np.corrcoef(dp-d352,qd2[:,0]-d352)[0,1])
# expected scatter of ours - Dyrek-type on the same photons
dts=ALL['WASP-107b'][0];SD=[]
for i in range(34):
    ld=v.ld[i];cols=v.rows[i][np.logical_not(v.m4.all(0)[v.rows[i]])];tt,y,s,T,D,F=prep(v,bincurve(v,cols),ld,[]);u=v.tm[v.use];z=dict(tt=tt,y=y,s=s*1e6,T=T,D=D,Tld=[])
    for j_ in (0,1): l=np.array(ld,float);l[j_]+=.02;z['Tld'].append(np.interp(tt,u,shape(v,u,l)[0]))
    p=J[i]['p'];dT=abs(tt[:,None]-tt[None])*24;L=np.linalg.cholesky(s**2*(p[0]**2*np.exp(-dT/.1)+p[1]**2*np.exp(-dT)+p[2]**2*np.eye(len(tt))));W=np.random.default_rng(i).standard_normal((300,len(tt)));row=[]
    B1=design(z,v,ld,'ours');_,_,bb=solve(B1,y[None],s,True,(0,));A=B1[bb[0]];clean=A@np.linalg.lstsq(A,y,rcond=None)[0]
    for Y in (clean+s*W,clean+W@L.T):
        a=solve(B1,Y,s,True,(0,))[0][0][0];
        for m in ('quad','dyrek'): c=solve(design(z,v,ld,m),Y,s,True,(0,))[0][0][0];row.append(np.std(a-c)*1e6)
    SD.append(row)
SD=np.array(SD);S=np.hypot(e,ep);print('expected sd of (ours - other model), same photons, over the bar sigma: white quad %.2f dyrek %.2f | with drift quad %.2f dyrek %.2f'%tuple(np.sqrt(np.mean((SD/S[:,None])**2,0))),' actual rms of residual/sigma: %.2f shipped'%np.sqrt(np.mean(stat(w,d,e,dp,ep)[1]**2)),'%.2f with 352'%np.sqrt(np.mean(stat(w,d352,e352,dp,ep)[1]**2)))
