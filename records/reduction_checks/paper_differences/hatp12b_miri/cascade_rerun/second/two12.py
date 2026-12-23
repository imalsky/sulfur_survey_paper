from barB import *
from sim5 import red
w,ed,dp,ep,X=pickle.load(open('/scratch/imalsky/h12_check/barB.pkl','rb'));v=load('HAT-P-12b');NBB=231   # 4 integrations per time bin
def prepb(cols,ld):
    y=bincurve(v,cols);u=v.use;tt=v.tm[u];y=y[u];y=np.where(clip(y),y,pd.Series(y).rolling(21,center=True,min_periods=1).median());y=y/np.median(y[-200:]);T,D=shape(v,tt,ld);IX=np.array_split(np.arange(len(tt)),NBB);m=lambda a:np.array([a[i].mean() for i in IX])
    s=1.4826*np.median(abs(np.diff(y)))/2**.5/np.sqrt(len(tt)/NBB);return m(tt),m(y),s,m(T),m(D)
LD=[v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-x)))] for x in w];CO=[np.flatnonzero((v.w>=a)&(v.w<c)&(v.x!=352)) for a,c in ed];Z=[prepb(c,l) for c,l in zip(CO,LD)];tt=Z[0][0]
allc=np.flatnonzero((v.w>=5)&(v.w<=12)&(v.x!=352)&(v.x!=193));Wh=prepb(allc,LD[12]);SY=Wh[1]/Wh[3]   # white systematics
# principal systematics of the other bins (transit divided out)
Q=np.array([z[1]/z[3] for z in Z]);Q=Q/Q.mean(1)[:,None]-1
MOD={'ours: ramp+line':('ramp',1,0,0),'ramp+quad':('ramp',2,0,0),'line, cut 1.3 h':('no',1,int(200/4),0),'line, cut 0.7 h':('no',1,int(100/4),0),'quad, cut 1.3 h':('no',2,50,0),'white syst.+line, cut 0':('no',1,0,1),'white syst.+line, cut 0.7 h':('no',1,25,1),'3 PCs+line, cut 0':('no',1,0,3),'3 PCs+line, cut 0.7 h':('no',1,25,3)}
def design(i,mod,cmY=None):
    kind,deg,cut,npc=MOD[mod];T,D=Z[i][3],Z[i][4];x=(tt-tt.mean())*4;g=np.arange(len(tt))>=cut;c=[D,T,T*x]+([T*x*x] if deg==2 else [])
    if npc:
        q=np.array(cmY) if cmY is not None else Q;o=np.delete(q,[k for k in (i-1,i,i+1) if 0<=k<len(q)],0)[:,g];o=o-o.mean(1)[:,None]
        if npc==1: cm=[o.mean(0)]
        else: U,S_,Vt=np.linalg.svd(o,full_matrices=False);cm=list(Vt[:npc])
        for a in cm: z=np.zeros(len(tt));z[g]=a/np.std(a);c.append(T*z*1e-3)
    if kind=='ramp': return np.array([np.stack(c+[T*np.exp(-r*(tt-tt[0]))],1)[g] for r in R1]),g,True
    return np.stack(c,1)[g][None],g,False
def fitm(i,mod,Y,cmY=None): B,g,r=design(i,mod,cmY);(o,),_,_=solve(B,Y[:,g],Z[i][2],r,(0,));return o
def summ(d1,d2,S):
    r=d1-d2;W=1/S**2;r=r-(r*W).sum(-1,keepdims=True)/W.sum();x=w-w.mean();x=x-(x*W).sum()/W.sum();sl=(r*x*W).sum(-1)/(x*x*W).sum();return np.median(abs(r/S),-1),sl,np.std(r-sl[...,None]*x,-1),np.mean(abs(r/S)>2,-1)
if __name__=='__main__':
    d0=v.o['rp']**2*1e6;RD={}
    for m in MOD:
        o=np.array([[a[0] for a in fitm(i,m,Z[i][1][None])] for i in range(25)])*1e6;o[:,0]+=d0;o[:,1]*=1.3 if 0 else 1;RD[m]=o;bar(w,o,dp,ep,'DATA vs CASCADe: '+m)
    e1=RD['ours: ramp+line'][:,1];S=np.hypot(e1,ep);print('two models on OUR light curves (data):')
    for m in list(MOD)[1:]: a=summ(RD['ours: ramp+line'][:,0],RD[m][:,0],S);print('   ours - %-30s median %.2f slope %+.0f scatter %.0f'%(m,a[0],a[1],a[2]),' | corr of (pub-ours) with (model-ours), slope removed %.2f'%np.corrcoef(np.polyval([-summ(RD['ours: ramp+line'][:,0],dp,S)[1]*-1,0],w)+dp-RD['ours: ramp+line'][:,0],np.polyval([a[1],0],w)+RD[m][:,0]-RD['ours: ramp+line'][:,0])[0,1])
    # simulation
    dT=abs(tt[:,None]-tt[None])*24;par=[];CL=[];LL=[];n=300
    for i in range(25):
        B_,g,_=design(i,'ours: ramp+line');_,_,b=solve(B_,Z[i][1][None],Z[i][2],True,(0,));A=B_[b[0]];p,C,_=red(dict(tt=tt,y=Z[i][1],s=Z[i][2]*1e6),A);par.append(p);CL.append(A@np.linalg.lstsq(A,Z[i][1],rcond=None)[0]);LL.append(np.linalg.cholesky(C))
    par=np.array(par);print('red amplitudes rms (0.1h,1h)',np.sqrt((par**2).mean(0)).round(2))
    rng=np.random.default_rng(5)
    # a common drift: wavelength-smooth part of the 1 h and 0.1 h noise measured from the residuals of the bins (coherent between bins)
    RES=np.array([(Z[i][1]-CL[i])/Z[i][3] for i in range(25)]);k=np.ones(5)/5;print('mean correlation of residuals between bins (12-min smooth): neighbours, far:',end=' ');Rs=np.array([np.convolve(r,np.ones(8)/8,'valid')[::8] for r in RES]);cc=np.corrcoef(Rs);print(np.mean(np.diag(cc,1)).round(2),np.mean([np.diag(cc,l).mean() for l in range(8,20)]).round(2))
    for lab,co in (('independent drift per bin',0),('all drift shared by the bins',1)):
        W=rng.standard_normal((25,n,len(tt)));K1=np.linalg.cholesky(np.exp(-dT/.1)+1e-9*np.eye(len(tt)));K2=np.linalg.cholesky(np.exp(-dT/1.)+1e-9*np.eye(len(tt)));g1=rng.standard_normal((25,n,len(tt)));g2=rng.standard_normal((25,n,len(tt)))
        if co: g1[:]=g1[:1];g2[:]=g2[:1]
        am=np.sqrt((par**2).mean(0));Y=np.array([CL[i]+Z[i][2]*(par[i,2]*W[i]+am[0]*g1[i]@K1.T+am[1]*g2[i]@K2.T) for i in range(25)])
        D={}
        for m in ('ours: ramp+line','ramp+quad','line, cut 1.3 h','line, cut 0.7 h'): D[m]=np.array([fitm(i,m,Y[i])[0] for i in range(25)]).T*1e6
        for npm in ('white syst.+line, cut 0','3 PCs+line, cut 0.7 h'):
            o=np.empty((60,25))
            for s_ in range(60):
                q=np.array([Y[i][s_]/Z[i][3] for i in range(25)]);q=q/q.mean(1)[:,None]-1
                for i in range(25): o[s_,i]=fitm(i,npm,Y[i][s_][None],q)[0][0]*1e6
            D[npm]=o
        print('SIM',lab)
        t=D['ours: ramp+line'];a=summ(t,np.zeros(25),S);print('   ours - truth: median %.2f slope %+.0f +- %.0f scatter %.0f'%(np.median(a[0]),a[1].mean(),a[1].std(),a[2].mean()))
        for m in list(D)[1:]: o=D[m];a=summ(t[:len(o)],o,S);b=summ(t[:len(o)],o,np.hypot(e1,e1));print('   ours - %-26s median %.2f (16-84%%: %.2f-%.2f) slope %+.0f +- %.0f scatter about line %.0f  >2sig frac %.3f'%(m,np.median(a[0]),*np.percentile(a[0],[16,84]),a[1].mean(),a[1].std(),a[2].mean(),a[3].mean()))
