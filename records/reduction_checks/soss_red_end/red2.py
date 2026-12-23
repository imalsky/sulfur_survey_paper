from red1 import *
from numpy.linalg import lstsq
C=299792.458;gr=np.arange(.8,2.9,1e-4)
def aces(f,ph=glob.glob(R+'data/inhouse_reductions/WASP-39b_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models/WAVE*')[0]):
    w=fits.getdata(ph)/1e4;y=fits.getdata(f).astype(float);k=(w>.78)&(w<2.95);w,y=w[k],y[k];return rebin(w,y)
def rebin(w,y):  # mean flux on the 0.1 nm grid
    c=np.concatenate([[0],np.cumsum(.5*(y[1:]+y[:-1])*np.diff(w))]);e=np.interp(np.r_[gr-5e-5,gr[-1]+5e-5],w,c);return np.diff(e)/1e-4
with h5py.File(DL+'hsrs.nc') as z: w=z['Vacuum Wavelength'][:]/1e3;y=z['SSI'][:]
k=(w>.78)&(w<2.95);HS=rebin(w[k],y[k]);HS[gr>w.max()]=np.nan
st=np.load('/home/imalsky/VULCAN_Project/vulcan-retrieval/data/stellar/phoenix_bt_settl_m00.npz')
def bt(T,g): i,j=np.argmin(abs(st['teff_k']-T)),np.argmin(abs(st['logg']-g));return np.interp(gr,st['wl_um'],st['flux'][i,j])
sc=np.arange(-4,4.001,.02)
def prep(m): return gf(np.where(np.isfinite(m),m,np.nanmedian(m)),8.)   # LSF sigma 0.8 nm
def left(lab,F,m,wins,nb=60,seed=1):
    """shift (nm) to add to lab in each window, bootstrap error, r"""
    g=np.isfinite(F)&(F>0);l=lab[g][::-1];y=np.log(F[g][::-1]);hp=lambda q:q-gf(q,12);cl=lambda q:np.clip(q,-.05,.05);Y=cl(hp(y));M=np.array([cl(hp(np.log(np.interp(l+s*1e-3,gr,m)))) for s in sc]);rng=np.random.default_rng(seed);o=[]
    def xc(q): a=Y[q]-Y[q].mean();c=M[:,q]-M[:,q].mean(1)[:,None];return c@a/np.sqrt((c*c).sum(1)*(a@a))
    for a,b in wins:
        q=np.flatnonzero((l>a)&(l<b));r=xc(q);i=int(np.argmax(r));bl=np.array_split(q,max(len(q)//20,3));B=[sc[np.argmax(xc(np.concatenate([bl[u] for u in rng.integers(0,len(bl),len(bl))])))] for _ in range(nb)];lo,hi=np.percentile(B,[16,84]);o.append((sc[i],max((hi-lo)/2,.02),r[i]))
    return np.array(o)
RH=109677.5834
def H(n1,n2): return 1e4/(RH*(1/n1**2-1/n2**2))
def show(n,o): print('  %-22s'%n,' '.join('%+5.2f(%.2f)%.2f'%tuple(x) for x in o),flush=True)
if __name__=='__main__':
    print('window centres',[(a,b) for a,b in WIN],'\nvalues: nm to ADD to (CRDS map + the visit constant), (error) and correlation');RES={}
    for n,(T,g,Ta,ga) in VIS.items():
        w,F,p,h=visit(n);F=F[:2048];co=np.nanmedian(w-MAP);good=np.zeros(2048,bool);good[5:2043]=True;F=np.where(good,F,np.nan)
        f=glob.glob(R+f'data/inhouse_reductions/{n}_SOSS/exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models/lte0{Ta}-{ga:.2f}-0.0*');T_={'BT-Settl':bt(T,g)}
        if f: T_['PHOENIX-ACES']=aces(f[0])
        if n in('WASP-39b','WASP-96b','WASP-166b'): T_['solar atlas']=HS
        k0=(MAP>.95)&(MAP<2.1);print('==',n,'PWCPOS',p)
        for t,m in T_.items():
            q=left(MAP,F,prep(m),((.95,1.35),(1.42,1.78)));c0=np.average(q[:,0],weights=q[:,1]**-2.);o=left(MAP+c0*1e-3,F,prep(m),WIN);RES[n,t]=(c0,o);show('%s c=%+.2f'%(t,c0),o)
        if p: d=(past(X,p)-MAP)*1e3;c1=d[k0].mean();print('  %-22s'%('PASTASOSS c=%+.2f'%c1),' '.join('%+5.2f          '%(d[(MAP>a)&(MAP<b)].mean()-c1) for a,b in WIN))
    for f,m,lab in (('jw01538066001_03101_00001-seg001',HS,'P330E, solar atlas'),('jw06606042001_03102_00001-seg001',HS,'P330E 2nd, solar atlas'),('jw01538066001_03101_00001-seg001',None,'P330E, ACES 5800'),('jw06606042001_03102_00001-seg001',None,'P330E 2nd, ACES 5800'),('jw01538066001_03101_00001-seg001',bt(5800,4.5),'P330E, BT-Settl'),('jw01536073001_03101_00001-seg001','lte09400-4.00','BD+60, ACES 9400'),('jw01539047001_03101_00001-seg001','lte09400-4.00','BD+60 2nd, ACES 9400'),('jw01536072001_03101_00001-seg001','lte07800-4.00','J1757132, ACES 7800'),('jw01536074001_03101_00001-seg001','lte08400-4.00','HD2811, ACES 8400'),('jw03279001001_04101_00001-seg005','lte08400-4.00','HD133112, ACES 8400')):
        F,p,e,t,nn=pix(DL+f+'_nis_x1dints.fits');m=aces(DL+('lte05800-4.50' if m is None else m)+'-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits') if m is None or isinstance(m,str) else m
        d=(past(X,p)-MAP)*1e3;c1=d[(MAP>.95)&(MAP<2.1)].mean();wins=WIN if 'BD' not in lab and 'ACES 7' not in lab and 'ACES 8' not in lab else ((.90,1.0),(1.0,1.15),(1.2,1.35),(1.5,1.6),(1.6,1.78),(1.85,2.0),(2.1,2.22),(2.3,2.5),(2.45,2.6),(2.55,2.72),(2.65,2.8))
        q=left(MAP,F,prep(m),((.98,1.35),(1.55,1.78)));c0=np.average(q[:,0],weights=q[:,1]**-2.);print('==',lab,'PWCPOS',p,'' if wins is WIN else wins);show('map c=%+.2f'%c0,left(MAP+c0*1e-3,F,prep(m),wins));print('  %-22s'%('PASTASOSS c=%+.2f'%c1),' '.join('%+5.2f          '%(d[(MAP>a)&(MAP<b)].mean()-c1) for a,b in wins))
    print('Pfund lines um',[round(H(5,n),4) for n in range(11,20)],'Br',[round(H(4,n),4) for n in range(7,14)])
    pickle.dump(RES,open('/scratch/imalsky/tmp_redend/red2.pkl','wb'))
