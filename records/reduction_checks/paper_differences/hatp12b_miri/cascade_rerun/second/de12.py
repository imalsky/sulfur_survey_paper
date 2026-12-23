from barB import *
RW='/scratch/imalsky/h12_cascade/rows/';W='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work/'
v=load('HAT-P-12b');P0=v.o['rp']**2;SETS=((5.2,7.),(7.,9.),(9.,10.))
def ldw(x): return v.ld[int(np.argmin(abs(.5*(v.lo+v.hi)-x)))]
class U: pass
SEEN=set()
def fitlc(t,y,t0,per,x,cut=0,ramp=True,quad=False,a=None,inc=None,extra=None,scale=1.):
    q=U();q.o=dict(t0_bmjd=t0,a_rs=a or v.o['a_rs'],inc=inc or v.o['inc'],rp=v.o['rp']);q.per=per;t=t[cut:];y=y[cut:];g=clip(y);t=t[g];y=y[g]/np.median(y[g][-len(y)//4:]);T,D=shape(q,t,ldw(x));z=(t-t.mean())*4
    A=[]
    for r in (np.geomspace(5,100,40)/scale if ramp else [None]): A.append(np.stack([D,T,T*z]+([T*z*z] if quad else [])+([T*np.exp(-r*(t-t[0]))] if ramp else [])+([] if extra is None else [T*(e[cut:][g]-e[cut:][g].mean()) for e in extra]),1))
    A=np.array(A);sc=np.sqrt((A**2).mean(1,keepdims=True));A=A/sc;N=np.linalg.inv(np.einsum('rni,rnj->rij',A,A));c=np.einsum('rij,rnj,n->ri',N,A,y);chi=((y-np.einsum('rni,ri->rn',A,c))**2).sum(1);s2=chi.min()/(len(y)-A.shape[2]-1);w=np.exp(-.5*(chi-chi.min())/s2);w/=w.sum();d=c[:,0]/sc[:,0,0];m=w@d;return (P0+m)*1e6,np.sqrt(w@(N[:,0,0]*s2/sc[:,0,0]**2+(d-m)**2))*1e6,len(y)*np.log(chi.min()/len(y))+(A.shape[2]+ramp)*np.log(len(y))
def three(F,wv,t,t0,per,**k):
    o=[fitlc(t,np.nansum(F[:,(wv>=a)&(wv<b)],1),t0,per,.5*(a+b),**k) for a,b in SETS];return ' '.join('%.0f+-%.0f'%x[:2] for x in o)+'  colour(9-10 minus 5.2-7) %+.0f'%(o[2][0]-o[0][0]),o
print('== spectra in the three ranges (inverse-variance mean of bins)')
w,ed,dp,ep,X=pickle.load(open('/scratch/imalsky/h12_check/barB.pkl','rb'))
print('CASCADe published',[round(np.average(dp[(w>a)&(w<b)],weights=ep[(w>a)&(w<b)]**-2.)) for a,b in SETS]);tv=v.tm[v.use];good=v.x!=352
for lab,k in (('ours ramp',{}),('ramp cut 100',dict(cut=100)),('line cut 200',dict(ramp=False,cut=200)),('quad cut 200',dict(ramp=False,quad=True,cut=200))): print('1281',lab,three(v.f[v.use][:,good],v.w[good],tv,v.o['t0_bmjd'],v.per,**k)[0])
print('== slit visit');z=np.load(RW+'slit_img.npz');t=z['t'].astype(np.float64);on=np.load(W+'slit_blank_on.npy');T0=v.o['t0_bmjd']+v.per*np.round((np.median(t)-v.o['t0_bmjd'])/v.per);print('span h rel. to T0',(t[[0,-1]]-T0)*24,'theirs T0 diff min',(float(np.load(W+'slit_bins.npz')['T0'])-T0)*1440)
wv=z['wave'];ex=[(z[n]-z[n].mean())/z[n].std() for n in ('pos','wid')]
for h in ('4.5','2.5'):
    for lab,F in (('sky left',z['f'+h]),('side sky',z['f'+h]-z['sky2']*z['n'+h]),('blank sky',z['f'+h]-on*z['n'+h])):
        for l2,k in (('ramp cut 50',dict(cut=50)),('ramp cut 300',dict(cut=300)),('line cut 400',dict(cut=400,ramp=False)),('quad cut 400',dict(cut=400,ramp=False,quad=True))):
            s,o=three(F,wv,t,T0,v.per,**k);s2,_=three(F,wv,t,T0,v.per,extra=ex,**k);print(h,lab,l2,s,'| with pos,width:',s2.split('colour')[0],s2.split()[-1])
sc=on.copy()
for k18 in (.82,1.18):
    for h in ('4.5','2.5'): print('blank sky x',k18,h,three(z['f'+h]-k18*on*z['n'+h],wv,t,T0,v.per,cut=300,extra=ex)[0])
print('== sky left under trace: effect on 1281 depths');S=np.load(glob.glob(R+'HAT-P-12b_MIRI_LRS/mirimage/Stage3/*/*/S3_miri_sky_excess.npz')[0]);print({k:S[k].shape for k in S.files if S[k].ndim})
with h5py.File(glob.glob(R+'HAT-P-12b_MIRI_LRS/mirimage/Stage3/*/*/*SpecData.h5')[0]) as h: sk=np.median(h['skylev'][:],0).astype(float);st=np.median(h['stdspec'][:],0);yy=h['y'][:]
c=S['correction'];c=c if c.shape[0]==len(v.x) else c.T;src=c.shape[1]//2+1
for hw in (4,5):
    add=(sk[:,None]*c[:,src-hw:src+hw+1]).sum(1);dd=-dp.mean()*0-np.array([np.nansum(add[(v.w>=a)&(v.w<b)])/np.nansum(st[(v.w>=a)&(v.w<b)])*18500 for a,b in ed]);print('half width',hw,'dilution ppm in bins',dd.round(0)[::3],'slope of (removed - left) %.0f ppm/um'%(-np.polyfit(w,dd,1,w=1/ep)[0]))
print('== injections, own code, 1.83% flat');RP=np.sqrt(.0183)
def inj(n,h1,f0=.58,fd=.38,**k):
    z=np.load(RW+'blank_%s.npz'%n);print(z['t'].dtype,end=' ') if n not in SEEN else None;SEEN.add(n);t=z['t'].astype(np.float64);t=t-2400000.5 if t[0]>2e6 else t;g=(t-t[0])*24<=h1;t=t[g];F=z['f'][g];wv=z['wave0009'];L=t[-1]-t[0];per=v.per*fd*L/(2.34/24);t0=t[0]+f0*L;o=[];q=U();q.o=dict(t0_bmjd=t0,a_rs=v.o['a_rs'],inc=v.o['inc'],rp=RP);q.per=per
    for a,b in SETS: y=np.nansum(F[:,(wv>=a)&(wv<b)],1)*shape(q,t,ldw(.5*(a+b)))[0];r=fitlc(t,y,t0,per,.5*(a+b),**k);o.append((r[0]-18300,r[1],r[2]))
    return ' '.join('%+.0f+-%.0f'%x[:2] for x in o),o,L*24
US={'TOI-1442':99,'TOI-1075':99,'TOI-561':99,'GJ1132':99,'TOI-1416':99,'TOI-500':99,'WASP-17a':2.85,'WASP-17b':3.55,'HAT-P-26':2.45}
for n,h1 in US.items(): print('%-9s'%n,'%.1f h'%inj(n,h1)[2],'ramp cut 6:',inj(n,h1,cut=6)[0],'| line cut .21:',inj(n,h1,cut=int(.21*inj(n,h1)[2]*150),ramp=False)[0])
print('WASP-17b, other places and lengths (ramp)');
for f0,fd in ((.58,.38),(.5,.38),(.66,.38),(.58,.25),(.5,.25),(.7,.25)): print(f0,fd,inj('WASP-17b',3.55,f0,fd,cut=6)[0],'| r up to 100/ down to 1 per day:',inj('WASP-17b',3.55,f0,fd,cut=6,scale=5)[0])
print('== early settling at 9-10 um: flux relative to hour 2.0-2.35 (ppm) in 15 min steps')
def early(t,y): h=(t-t[0])*24;ref=np.median(y[(h>2.0)&(h<2.35)]);return [int((np.median(y[(h>=a)&(h<a+.25)])/ref-1)*1e6) for a in np.arange(0,2.3,.25)]
for a,b in SETS:
    print((a,b),'1281',early(v.tm,np.nansum(v.f[:,good&(v.w>=a)&(v.w<b)],1)))
    for n in ('WASP-17b','WASP-17a','HAT-P-26','TOI-1442'): q=np.load(RW+'blank_%s.npz'%n);wv=q['wave0009'];print('       ',n,early(q['t'],np.nansum(q['f'][:,(wv>=a)&(wv<b)],1)))
