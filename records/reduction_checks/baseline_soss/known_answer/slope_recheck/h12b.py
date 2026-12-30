import sys;sys.dont_write_bytecode=True;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check')
from h12 import *
import os,shutil,glob as gl
from scipy.optimize import least_squares
# --- 0. velocity header; what sets the few bins where chains and column prediction differ
f=gl.glob(R+'data/inhouse_reductions/HAT-P-12b_SOSS/uncal/*uncal.fits')+gl.glob(R+'data/inhouse_reductions/HAT-P-12b_SOSS/uncal/*/*uncal.fits')
print('uncal files',len(f))
if f:
    for e in (0,1):
        H=fits.getheader(f[0],e);print({k:H[k] for k in H if any(s in k for s in ('JWST_D','VELO','PWCPOS','TARG_RA','TARG_DEC'))})
def fit(t,y,orb,ld):
    y=y/np.nanmedian(y);T,D=shp(t,orb,ld);c=np.linalg.lstsq(np.stack([T,T*(t-t.mean()),D],1),y,rcond=None)[0];return (c[2]/c[0]+orb['rp']**2)*1e6
for o in ('order1','order2'):
    a4,b4=g(A0,o,'Stage4_sci/*/*/*LCData.h5'),g(B0,o,'Stage4_sci/*/*/*LCData.h5');p0,n=post(A0,None,o),post(B0,None,o);oa,ob=[json.load(open(z+'/orbit.json'))['detectors'][o] for z in (A0,B0)];e=(.5*(p0.dlo+p0.dhi)).values
    same=np.array([np.array_equal(a4['data'][i],b4['data'][i]) and np.array_equal(a4['mask'][i],b4['mask'][i]) for i in range(len(e))]);z=[]
    for i in range(len(e)):
        r=[]
        for q,orb in ((a4,oa),(b4,ob)):
            t=q['time'].astype(np.float64);k=usable(t)&(q['mask'][i]==0);r+=[fit(t[k],q['data'][i][k].astype(float),orb,q['exotic-ld_quad'][i]),int((q['mask'][i][usable(t)]!=0).sum())]
        z.append(r)
    z=np.array(z);ch=(n.d-p0.d).values;pr=z[:,2]-z[:,0]
    print(o,'bins with identical light curve and mask',same.sum(),'their largest chain change %.3f sigma'%(abs(ch/e)[same].max() if same.any() else 0),'| my fit, pipeline mask only: change residual rms %.1f ppm, max %.2f sigma, chains minus fit max %.2f sigma'%((ch-pr).std(),abs((ch-pr)/e).max(),abs((n.d.values-z[:,2])/e).max()),'| masked points old/new',int(z[:,1].sum()),int(z[:,3].sum()))
# --- 1. the slope
from exotic_ld import StellarLimbDarkening as SLD
LDP='/scratch/imalsky/tmp_h12ld';os.makedirs(LDP,exist_ok=True)
if not os.path.lexists(LDP+'/stagger'): os.symlink(R+'data/reduction_reference_files/exotic_ld_data/stagger',LDP+'/stagger')
sld=SLD(M_H=-.2,Teff=4665,logg=4.614,ld_model='stagger',ld_data_path=LDP,verbose=2);sp=fits.open('/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_spectrace_0023.fits')
L={o:g(B0,o,'Stage4_pub/*/*/*LCData.h5') for o in ('order1','order2')};OUR={o:json.load(open(B0+'/orbit.json'))['detectors'][o] for o in L};HL={}
for o in L:
    q=sp[int(o[-1])].data;HL[o]=np.array([sld.compute_quadratic_ld_coeffs([a*1e4,b*1e4],'custom',q['WAVELENGTH']*1e4,q['THROUGHPUT']) for a,b in zip(L[o]['wave_low'],L[o]['wave_hi'])])
print('LC keys with ld or white',[k for k in L['order1'] if 'ld' in k or 'white' in k])
D3={o:g(B0,o,'Stage3/*/*/*SpecData.h5') for o in L};T=D3['order1']['time'].astype(np.float64);Wt={};WLD={}
for o,(lo,hi) in {'order1':(.85,2.81),'order2':(.63,.85)}.items():
    B=D3[o];F=B['optspec'].reshape(len(T),-1).astype(float);w=B['wave_1d'];k=(w>lo)&(w<hi)&((B['optmask'].reshape(F.shape)!=0).mean(0)<.5)&(B['x']!=150);Wt[o]=F[:,k].sum(1);wm=.5*(L[o]['wave_low']+L[o]['wave_hi']);m=np.median(F[:,k],0);WLD[o]=[np.average(np.interp(w[k],wm,L[o]['exotic-ld_quad'][:,i]),weights=m) for i in (0,1)];Wt[o]/=np.median(Wt[o])
K=215.032;ar0=.03767/.679*K;dar=ar0*np.hypot(.00063/.03767,.013/.679);ci,si=np.cos(np.radians(89.1)),np.sin(np.radians(89.1));b0=ar0*ci;db=np.sqrt((ci*dar)**2+(ar0*si*np.radians(.24))**2);print('their priors a/Rs %.3f+-%.3f b %.3f+-%.3f'%(ar0,dar,b0,db))
def tm(t,t0,a,b,rp,u1,u2):
    p=batman.TransitParams();p.t0=t0;p.per=PER;p.a=a;p.inc=np.degrees(np.arccos(b/a));p.ecc=0.;p.w=90.;p.u=[u1,u2];p.limb_dark='quadratic';p.rp=rp;return batman.TransitModel(p,t).light_curve(p)
def joint(orders,use,prior=True,lin=True,fixu=None):
    t=T[use];tc=t-t.mean();sg={o:3e-4 for o in orders};nq=1 if fixu else 3
    def res(v):
        r=[(v[1]-ar0)/dar,(v[2]-b0)/db] if prior else []
        for i,o in enumerate(orders):
            q=v[3+nq*i:3+nq*(i+1)];u=fixu[o] if fixu else q[1:];m=tm(t,v[0],v[1],v[2],q[0],*map(float,u));X=np.stack([m,m*tc],1) if lin else m[:,None];y=Wt[o][use];r=np.r_[r,(y-X@np.linalg.lstsq(X,y,rcond=None)[0])/sg[o]]
        return r
    n=len(orders);x=[60115.44795,11.7,.24]+([.137] if fixu else [.137,.4,.2])*n;lo=[60115.4,8,0]+([.1] if fixu else [.1,-.5,-1])*n;hi=[60115.5,15,.8]+([.17] if fixu else [.17,1.5,1.5])*n;xs=[1e-4,.05,.02]+([1e-3] if fixu else [1e-3,.1,.1])*n
    for _ in range(4):
        s=least_squares(res,x,bounds=(lo,hi),x_scale=xs);x=s.x;r=s.fun[2 if prior else 0:].reshape(n,-1)
        for i,o in enumerate(orders): sg[o]*=r[i].std()
    C=np.linalg.pinv(s.jac.T@s.jac);return dict(t0_bmjd=x[0],a_rs=x[1],inc=np.degrees(np.arccos(x[2]/x[1])),rp=x[3]),x[2],C[2,2]**.5,C[1,1]**.5,x
al=T>T[0];us=usable(T);JO={};B2=['order1','order2']
for nm,ar in (('joint, their settings (spot kept, flat baseline, priors)',(B2,al,True,False)),('joint, our window and slope, priors',(B2,us,True,True)),('joint, our window and slope, no priors',(B2,us,False,True)),('joint, our LD, window and slope, no priors',(B2,us,False,True,WLD)),('order 1 alone, free LD, no priors',(['order1'],us,False,True)),('order 1 alone, our LD, no priors',(['order1'],us,False,True,WLD))):
    o_,b,eb,ea,x=joint(*ar);JO[nm]=o_;print('%-58s t0 %.6f b %.3f+-%.3f a/Rs %.3f+-%.3f inc %.3f rp %.5f'%(nm,o_['t0_bmjd'],b,eb,o_['a_rs'],ea,o_['inc'],o_['rp']),'LD',x[4:6].round(3) if len(ar)<5 else 'fixed')
print('ours (b, a/Rs):',{o:(round(OUR[o]['a_rs']*np.cos(np.radians(OUR[o]['inc'])),3),round(OUR[o]['a_rs'],3)) for o in OUR})
TA='Table A.1 (b .258, a/Rs 11.69, t0 .447938)';JO[TA]=dict(t0_bmjd=60115.447938,a_rs=11.69,inc=np.degrees(np.arccos(.258/11.69)),rp=.1373)
for o in ('order1','order2'):
    N=post(B0,None,o,var='pub');E=np.loadtxt(B0+f'/{o}/bins_pub.txt');P=pd.read_csv(R+f'records/published_spectra/pass_bar_references/HAT-P-12b/SOSS_order{o[-1]}_Heinke.csv',index_col=0);P=P.iloc[[int(np.argmin(abs(P.wave_low-a)+abs(P.wave_hig-b))) for a,b in E]];dp=P['rp/rs'].values**2*1e6;ep=P['rp/rs'].values*(P['rp/rs_err_low']+P['rp/rs_err_hih']).values*1e6;e=.5*(N.dlo+N.dhi).values;w=E.mean(1);l=L[o];t=l['time'].astype(np.float64);l0=l['exotic-ld_quad']
    print('\n'+o,'LD theirs minus ours, median u1 %+.3f u2 %+.3f;'%tuple(np.median(HL[o]-l0,0)),'along the band',(HL[o]-l0)[::max(len(w)//6,1)].round(3).tolist())
    def run(tag,orb,ld,spot=False,lin=True):
        d=[]
        for i in range(len(w)):
            k=(us if not spot else (t-t[0]>=87/86400))&(l['mask'][i]==0);y=l['data'][i][k].astype(float);y/=np.median(y);tt=t[k];M,DD=shp(tt,orb,ld[i]);X=np.stack([M,DD]+([M*(tt-tt.mean())] if lin else []),1);c=np.linalg.lstsq(X,y,rcond=None)[0];d.append((c[1]/c[0]+orb['rp']**2)*1e6)
        s,r=stat(w,np.array(d),e,dp,ep);print('%-76s slope %+7.1f +- %.1f = %+.2f scaled errors, median %.3f, offset %+.0f, chi2/dof %.3f %s'%(tag,s['slope'],s['serr'],s['nsig'],s['med'],s['off'],s['chi'],'PASS' if abs(s['nsig'])<3 else 'FAIL'),flush=True);return s
    s,r=stat(w,N.d.values,e,dp,ep);print('chains: slope %+.1f = %+.2f scaled errors'%(s['slope'],s['nsig']))
    run('my fit, our orbit, our LD',OUR[o],l0);run('our orbit, their LD',OUR[o],HL[o])
    for k in JO: run(k+' | our LD',JO[k],l0);run(k+' | their LD',JO[k],HL[o])
    run('all theirs: Table A.1 orbit, their LD, spot kept, flat baseline',JO[TA],HL[o],True,False)
print('ld dir MB',sum(os.path.getsize(os.path.join(r,q)) for r,_,fs in os.walk(LDP) for q in fs)/1e6);shutil.rmtree(LDP)
