# slit visit in the published 0.2 um bins, own fitter: slope and bar of ours, CASCADe published and slit against one another
from barB import *
RW='/scratch/imalsky/h12_cascade/rows/';on=np.load('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/slit_blank_on.npy')
v=load('HAT-P-12b');w,ed,dp,ep,X=pickle.load(open('/scratch/imalsky/h12_check/barB.pkl','rb'));ours=X['0009, ours (ramp free, linear)'];z=np.load(RW+'slit_img.npz');t=z['t'].astype(np.float64);wv=z['wave'];T0=v.o['t0_bmjd']+v.per*np.round((np.median(t)-v.o['t0_bmjd'])/v.per);v.o['t0_bmjd']=T0
def sl(F,cut,ramp,quad):
    o=[]
    for a,b in ed:
        y=np.nansum(F[:,(wv>=a)&(wv<b)],1)[cut:];tt=t[cut:];g=clip(y);y=y[g]/np.median(y[g][-200:]);u=v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-.5*(a+b))))];T,D=shape(v,tt[g],u);x=tt[g]-tt[g].mean();r=fit(tt[g],y,T,D,ramp,T*(x*4)**2 if quad else None);o.append((r['d']*1e6+v.o['rp']**2*1e6,r['e']*1e6))
    return np.array(o)
rng=(w>5.2)&(w<10)
for h in ('4.5','2.5'):
    F=z['f'+h]-on*z['n'+h]
    for lab,c,r,q in (('ramp cut 50',50,True,False),('ramp cut 300',300,True,False),('quad cut 400',400,False,True),('line cut 400',400,False,False)):
        s=sl(F,c,r,q);print('\nslit',h,lab)
        for n,o in (('ours - slit',ours),('CASCADe published - slit',np.c_[dp,ep]),('ours, line cut 200 - slit',X['0009, no ramp, trim 200'])):
            d=(o[:,0]-s[:,0])[rng];e=np.hypot(o[:,1],s[:,1])[rng];x=w[rng];A=np.stack([np.ones(len(x)),x-7.5],1);b=np.linalg.lstsq(A/e[:,None],d/e,rcond=None)[0];C=np.linalg.inv((A/e[:,None]).T@(A/e[:,None]));c0=(((d-np.average(d,weights=e**-2.))/e)**2).sum();g=x>9;print('  %-26s mean %+.0f slope %+.0f+-%.0f ppm/um | chi2 about a constant %.0f, line %.0f, n %d | 9-10 um %+.0f+-%.0f'%(n,b[0],b[1],C[1,1]**.5,c0,(((d-A@b)/e)**2).sum(),len(x),np.average(d[g],weights=e[g]**-2.),(e[g]**-2.).sum()**-.5))
