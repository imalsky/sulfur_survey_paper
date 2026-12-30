from gp5 import *
from p import stat
W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight/rate/w107_seg%03d_unflag.npz'
z=[np.load(W%i) for i in range(1,11)];print({k:z[0][k].shape for k in z[0]},int(z[0]['row0']))
r=np.concatenate([a['rate'] for a in z]).astype(float);dq=np.concatenate([a['dq'] for a in z]);r0=int(z[0]['row0']);C=np.arange(4,4+r.shape[2])
zp=np.load(W.replace('unflag','prod')%1);dp=zp['dq'];j=352-int(zp['row0']);print('prod DQ bit0 share, row 352, cols 31-41',[(int(c),round(float(((dp[:,j,c-4]&1)>0).mean()),2)) for c in range(31,42)]);print('unflag',[(int(c),round(float(((dq[:,352-r0,c-4]&1)>0).mean()),2)) for c in range(31,42)])
v=load('WASP-107b');bg=((C>=11)&(C<25))|((C>=48)&(C<60));ap=(C>=31)&(C<=41)
b=np.where((dq&1)>0,np.nan,r)[:,:,bg];m=np.nanmedian(b,2,keepdims=True);s=1.4826*np.nanmedian(abs(b-m),2,keepdims=True);b=np.where(abs(b-m)>5*s,np.nan,b);d=r-np.nanmean(b,2)[:,:,None];d=d[:,:,ap]
P=np.nanmedian(d,0);bad=((dq[:,:,ap]&1)>0)|np.logical_not(np.isfinite(d));sg=1.4826*np.nanmedian(abs(np.diff(d,axis=0)),0)/2**.5
rl=np.nansum(np.where(bad,P,d),2)/P.sum(1);bad|=abs(d-P*rl[:,:,None])>7*sg;d=np.where(bad,P*rl[:,:,None],d)
rows=np.arange(r0,r0+r.shape[1]);tt=v.tm[v.use];ld=v.ld[13];d0=v.o['rp']**2
def dep(y,q=None):
    y=y[v.use];k=clip(y);T,D=shape(v,tt[k],ld);y=y[k]/np.median(y[k][-1000:]);o=fit(tt[k],y,T,D);return (d0+o['d'])*1e6,o['e']*1e6
c0=int(np.flatnonzero(C[ap]==36)[0]);F={}
for nm,opt,drop in (('box, centre used',0,0),('box, centre dropped',0,1),('optimal, centre used',1,0),('optimal, centre dropped',1,1)):
    w=np.ones(d.shape[1:]) if not opt else P/sg**2;w=w.copy();i=int(352-r0)
    prof=(P*w).sum(1)[i]
    if drop: w[i,c0]=0;
    f=(d*w).sum(2)
    f=f/np.array([(P[a]*w[a]).sum()/np.median(v.f[:,int(np.flatnonzero(v.x==rows[a])[0])]) if rows[a] in v.x else 1 for a in range(len(rows))])   # production flux scale (row weights)
    F[nm]=f;g=lambda *R:dep(f[:,[int(a-r0) for a in R]].sum(1))
    print('%-26s'%nm,*['%s %.0f+-%.0f |'%(l,*g(*R)) for l,R in (('350',(350,)),('351',(351,)),('352',(352,)),('353',(353,)),('350+351',(350,351)),('350-352',(350,351,352)))])
q=pd.read_pickle(D_+'P107.pkl');pub=pd.read_csv('/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/WASP-107b/MIRI_LRS_Dyrek_pinned.csv',index_col=0);P_=pub.iloc[[int(np.argmin(abs(pub.wave_low-a))) for a in v.lo]];dpb=P_['rp/rs'].values**2*1e6;ep=P_['rp/rs'].values*(P_['rp/rs_err_low']+P_['rp/rs_err_hih']).values*1e6;w=.5*(v.lo+v.hi)
for nm,f in F.items():
    g=lambda *R:dep(f[:,[int(a-r0) for a in R]].sum(1));A=g(350,351);B=g(350,351,352);d_=q.d.values.copy();e_=(.5*(q.dlo+q.dhi)).values.copy();d_[13]+=B[0]-A[0];e_[13]*=B[1]/A[1]
    for lab,fo,fp in (('352 in',1,1),('352 in, ours x1.83',1.83,1),('352 in, both x1.83',1.83,1.83)):
        s_,rr=stat(w,d_,e_*fo,dpb,ep*fp);print(nm,'|',lab,'| bin %.0f+-%.0f shift %+.0f | bin6.90 %+.2f median %.3f >2: %d/34 ratio %.2f slope %.2f'%(d_[13],e_[13],B[0]-A[0],rr[13],np.median(abs(rr)),(abs(rr)>2).sum(),np.median(e_*fo/(ep*fp)),abs(s_['nsig'])))
# stage 3 rows direct for comparison
for R in ((350,),(351,),(352,),(350,351)): print('Stage 3',R,'%.0f+-%.0f'%dep(bincurve(v,[int(np.flatnonzero(v.x==a)[0]) for a in R])))
