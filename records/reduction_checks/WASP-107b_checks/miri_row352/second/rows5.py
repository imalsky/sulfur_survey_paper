import sys; sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check')
from r107 import *
from multiprocessing import Pool
import pickle
OUT='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check/rows5.pkl'
def one(t):
    v=load(t);sel=np.flatnonzero((v.w>4.95)&(v.w<10.05));tt0=v.tm[v.use];d0=v.o['rp']**2;out=[]
    for j in sel:
        y=bincurve(v,[j])[v.use];k=clip(y);ld=v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-v.w[j])))];tt=tt0[k];y=y[k]/np.median(y[k][-(len(y)//4):])
        T,D=shape(v,tt,ld);o=fit(tt,y,T,D,v.ramp)
        out.append((int(v.x[j]),v.w[j],(d0+o['d'])*1e6,o['e']*1e6,o['r1'],o['s']*1e6,float(np.median(v.f[:,j]))))
    return t,pd.DataFrame(out,columns='row w d e r1 s flux'.split())
if __name__=='__main__':
    with Pool(5) as p: X=dict(p.map(one,list(VIS)))
    pickle.dump(X,open(OUT,'wb'))
    Z={}
    for t,q in X.items():
        d=q.d.values;e=q.e.values;h=d[1:-1]-.5*(d[:-2]+d[2:]);he=np.sqrt(e[1:-1]**2+.25*(e[:-2]**2+e[2:]**2));z=h/he
        rb=d-pd.Series(d).rolling(15,center=True,min_periods=5).median().values;Z[t]=pd.Series(rb,index=q.row)
        ac=[np.corrcoef(rb[:-l],rb[l:])[0,1].round(2) for l in (1,2,3,4,5,6)]
        print(t,'rows',len(q),'median err',np.median(e).round(0),'high-pass z: rms %.2f, robust %.2f'%(np.sqrt(np.mean(z**2)),1.4826*np.median(abs(z))),'resid std',rb.std().round(0),'autocorr lag1-6',ac,'row352 resid',round(float(Z[t].get(352,np.nan))),'err',round(float(q.e[q.row==352].iloc[0])))
        for m in (2,3,4,5,6):
            n=len(d)//m;B=(d[:n*m].reshape(n,m)).mean(1);Be=np.sqrt((e[:n*m].reshape(n,m)**2).sum(1))/m;h=B[1:-1]-.5*(B[:-2]+B[2:]);he=np.sqrt(Be[1:-1]**2+.25*(Be[:-2]**2+Be[2:]**2));print('   block',m,'z rms %.2f robust %.2f'%(np.sqrt(np.mean((h/he)**2)),1.4826*np.median(abs(h/he))))
    C=pd.DataFrame(Z);print(C.corr().round(2));print(C.loc[336:366].round(0).to_string())
