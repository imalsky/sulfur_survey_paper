"""T3 refit from work/TARGET_bands.npz with position/width regressors; errors scaled by sqrt(chi2/dof)."""
import sys; sys.path.insert(0,'/home/imalsky/tmp/miri_sky_check/code')
from lib import *
import tomllib,json,batman
t=sys.argv[1]; s=star(t); wl=s['wl']; e=np.load(W+'work/eshape.npy')
if len(sys.argv)>2:
    z=np.load(glob.glob(W+f'out/{sys.argv[2]}*npz')[0]); a=frame(z['mean']*GAIN/z['flat']); b,_=clipmean(a,bgmask()); e=a/b-1
T=tomllib.load(open('/home/imalsky/VULCAN_Project/sulfur_survey_paper/code/reduction_pipeline/targets.toml','rb'))[t+'_MIRI_LRS']
BB=[(5,6),(6,7),(7,8),(8,9),(9,10),(8,10),(10,12)]
C=np.load(W+f'work/{t}_bands.npz')['C']
o=json.load(open(f'{ROOT}{t}_MIRI_LRS/orbit.json'))['detectors']['mirimage']
tm=np.array(s['time']).astype('=f8'); p=batman.TransitParams(); p.t0=o['t0_bmjd']; p.per=T['period']; p.a=o['a_rs']; p.inc=o['inc']; p.rp=o['rp']; p.ecc=0;p.w=90;p.u=[0.05,0.1];p.limb_dark='quadratic'
X0=(1-batman.TransitModel(p,tm).light_curve(p))/o['rp']**2
use=(tm-tm[0])*86400>=T.get('start_trim_s',144); x=tm-tm[0]
J=np.arange(20,31); q=C[:,20:31,0]-C[:,bgmask(),0].mean(1)[:,None]; cx=(q*J).sum(1)/q.sum(1); wd=(q*(J-cx[:,None])**2).sum(1)/q.sum(1)
def rob(v): 
    m=np.median(v); d=1.48*np.median(abs(v-m)); return np.clip(v,m-5*d,m+5*d)-m
cx,wd=rob(cx),rob(wd)
print(t,'n',use.sum(),'centroid sd %.4f'%cx.std(),'in-out centroid %.5f'%(cx[X0>.9].mean()-cx[(X0==0)&use].mean()))
bgm=bgmask()
def fit(Y,cov):
    A=[np.ones(use.sum()),x[use]-x[use].mean(),(x[use]-x[use].mean())**2,np.exp(-x[use]*24/.5),-X0[use]]
    if cov: A+= [cx[use]]
    A=np.stack(A,1); k=np.linalg.lstsq(A,Y[use],rcond=None)[0]; r=Y[use]-A@k; return k[0],k[4],r,np.linalg.inv(A.T@A)[4,4]
for cov in (0,1):
  for i,(a,b) in enumerate(BB):
    O,D,r,v=fit(C[:,:,i],cov); Cd=np.cov(r.T)*v; ro=(wl>=a)&(wl<b)
    M=np.eye(49)-np.outer(np.ones(49),bgm/bgm.sum()); Cd=M@Cd@M.T; O0=M@O; D0=M@D; sky=O[bgm].mean(); es=M@np.nanmean(e[:,ro],1)*sky
    S=O0[20:31].sum(); P=O0/S; lap=lambda f:-np.gradient(np.gradient(f)); L={'none':[], 'L(P2)':[lap(P**2)*S],'P.L(P)':[P*lap(P)*S],'L(P)':[lap(P)*S],'L(P2)+dP':[lap(P**2)*S,np.gradient(P)*S]}
    line=f'{"pos " if cov else ""}{a}-{b} box {1e6*D0[20:31].sum()/S:.0f} |'
    for nm,cols in(('ap+3',np.arange(17,34)),('|dx|3-12',np.array([j for j in range(13,38) if abs(j-25)>=3]))):
        for lb,ex in L.items():
            if nm!='ap+3' and lb!='none': continue
            A=np.stack([q[cols] for q in [O0,-es]+ex],1); Ci=np.linalg.pinv(Cd[np.ix_(cols,cols)]); K=np.linalg.inv(A.T@Ci@A); k=K@A.T@Ci@D0[cols]; q_=D0[cols]-A@k; nd=len(cols)-A.shape[1]; ch=q_@Ci@q_; f=max(1,np.sqrt(ch/nd))
            c=k[1]/k[0]; J_=np.array([-k[1]/k[0]**2,1/k[0]]); er=np.sqrt(J_@K[:2,:2]@J_)*f
            line+=f' {nm}/{lb} {c:+.2f}+-{er:.2f} ({ch/nd:.1f}) d{1e6*k[0]:.0f}|'
    print(line)
