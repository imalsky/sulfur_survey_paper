from o2 import *
import os
from exotic_ld import StellarLimbDarkening as SLD
REF='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/reduction_reference_files/exotic_ld_data/';LDP='/scratch/imalsky/tmp_redend/ld';os.makedirs(LDP,exist_ok=True)
for g in ('kurucz','mps1','mps2','stagger','Sensitivity_files'):
    for r,_,fs in os.walk(REF+g):
        os.makedirs(r.replace(REF.rstrip('/'),LDP),exist_ok=True)
        for q in fs:
            z=os.path.join(r,q).replace(REF.rstrip('/'),LDP)
            if not os.path.lexists(z): os.symlink(os.path.join(r,q),z)
BOR=(87.49,(.052162,141.11));al=n>=6;t,x,w,f=D[2];k2=np.flatnonzero((w>=LO)&(w<HI));k2b=np.flatnonzero((w>=HI)&(w<1.022));kall=np.flatnonzero((w>=.6)&(w<1.02));k1=np.arange(len(D[1][1]))
P1=pd.read_csv(R+'records/published_spectra/pass_bar_references/TOI-1130b/SOSS_order1_Barat.csv',index_col=0);dp=P1['rp/rs'].values**2*1e6;ep=P1['rp/rs'].values*(P1['rp/rs_err_low']+P1['rp/rs_err_hih']).values*1e6
b1=[np.flatnonzero((D[1][2]>=a)&(D[1][2]<b)) for a,b in zip(P1.wave_low,P1.wave_hig)]
wt=lambda o,k:np.nanmedian(D[o][3][:,k],0)
class G:   # quadratic LD per column, 10 nm sampling
    def __init__(s,m,T,g,M):
        s.k=SLD(M_H=M,Teff=T,logg=g,ld_model=m,ld_data_path=LDP,interpolate_type='trilinear' if m!='stagger' else 'nearest',verbose=0);s.c={}
    def __call__(s,o,w):
        gr=np.arange(.64,1.1,.01) if o==2 else np.arange(.85,2.83,.02)
        if o not in s.c: h=.005 if o==2 else .01;s.c[o]=np.array([s.k.compute_quadratic_ld_coeffs([(a-h)*1e4,(a+h)*1e4],'JWST_NIRISS_SOSSo%d'%o) for a in gr])
        return np.array([np.interp(w,gr,s.c[o][:,i]) for i in (0,1)]).T
o1l=h5py.File(glob.glob(A+'/order1/Stage4_sci/*/*/*LCData.h5')[0]);L1=o1l['exotic-ld_quad'][:];w1=.5*(o1l['wave_low'][:]+o1l['wave_hi'][:])
own=lambda o,w:ldat(w) if o==2 else np.array([np.interp(w,w1,L1[:,i]) for i in (0,1)]).T
S={'ours (MPS-ATLAS, 4360/4.55/0.11)':own}
for m,T,g,M in (('mps1',4360,4.55,.11),('mps1',4350,4.62,.3),('mps2',4350,4.62,.3),('kurucz',4350,4.62,.3),('phoenix',4350,4.62,0.),('stagger',4500,4.5,0.)):
    try: S['%s %d/%.2f/%.2f'%(m,T,g,M)]=G(m,T,g,M)
    except Exception as z: print('no',m,T,g,M,str(z)[:200])
W2=white(2,kall,al,inc=BOR[0],ecc=BOR[1],full=True);W1=white(1,k1,al,inc=BOR[0],ecc=BOR[1],full=True)
W2s=white(2,kall,al,inc=BOR[0],ecc=BOR[1],step=True,full=True);W1s=white(1,k1,al,inc=BOR[0],ecc=BOR[1],step=True,full=True)
OB=lambda q:(q['t0'],q['a'],BOR[0]);ours={o:tuple(orb['order%d'%o][z] for z in ('t0_bmjd','a_rs','inc')) for o in (1,2)}
def run(tag,ld,O1,O2,e,c1=None,c2=None,step=False,use=al):
    try: ub=[np.average(ld(2,w[k]),axis=0,weights=wt(2,k)) for k in (k2,k2b)];u1=[np.average(ld(1,D[1][2][k]),axis=0,weights=wt(1,k)) for k in b1]
    except Exception as z: print(tag,'FAILED',str(z)[:200]);return
    r=lin(2,[k2,k2b],use,O2,ub,ecc=e,cm=c2,step=step);r1=lin(1,b1,use,O1,u1,ecc=e,cm=c1,step=step);d=r1[:,0]-dp;W=1/(ep**2+r1[:,1]**2);off=(d*W).sum()/W.sum();s=np.polyfit(P1.wave,d-off,1,w=W**.5)[0]
    print('%-62s o2 bin %5.0f (LD %.3f %.3f) o2 red %5.0f | o1 minus Barat %+4.0f slope %+4.0f/um, scatter chi2 %.0f/%d'%(tag,r[0,0],*ub[0],r[1,0],off,s,((d-off)**2*W).sum(),len(d)),flush=True)
print('Barat: 2372 +- 13 (0.642-0.831), 2343 +- 24 (0.829-1.022)')
for q,ld in S.items():
    run('our orbits, our step | '+q,ld,ours[1],ours[2],(0.,90.),step=True)
    run('their orbit, CM | '+q,ld,OB(W1),OB(W2),BOR[1],W1['cm'],W2['cm'])
run('order 1 orbit for both, step | ours',own,ours[1],ours[1],(0.,90.),step=True)
post=n>=STEP;W2p=white(2,kall,post,inc=BOR[0],ecc=BOR[1]);W1p=white(1,k1,post,inc=BOR[0],ecc=BOR[1]);run('their orbit, trimmed before kink | ours',own,OB(W1p),OB(W2p),BOR[1],use=post)
run('their orbit, our step | ours',own,OB(W1s),OB(W2s),BOR[1],step=True)
# orbit uncertainty of our order 2 white fit carried to the depth
j=json.load(open(A+'/orbit.json'))['detectors']['order2']['estimates'];ub=[np.average(own(2,w[k2]),axis=0,weights=wt(2,k2))]
print('\ndepth of the bin against inclination (a refitted, order 2 white, step):')
for i in (86.8,87.2,87.49,87.7,87.976,88.235,88.6,89.2,89.9):
    q=white(2,kall,al,inc=i,step=True);q1=white(1,k1,al,inc=i,step=True);r=lin(2,[k2],al,(q['t0'],q['a'],i),ub,step=True)[0];r1=lin(2,[k2],al,(q1['t0'],q1['a'],i),ub,step=True)[0]
    print('inc %.3f a %.3f (o1: %.3f) depth %.0f, with the o1 orbit %.0f | white rms o2 %.3f o1 %.3f ppm'%(i,q['a'],q1['a'],r[0],r1[0],q['rms'],q1['rms']),flush=True)
