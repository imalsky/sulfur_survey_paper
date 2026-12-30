# HAT-P-12b SOSS rebuild: chains, csv, labels, columns, predicted change, pub bins bitwise
from e import *
from p import stat
import json,batman,warnings,hashlib;warnings.filterwarnings('ignore')
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d as gf
VN='HAT-P-12b_SOSS';A0,B0=O+VN,S+VN;PER=3.2130598;pd.set_option('display.width',240);SPOT=(60115.464605,60115.481271)
def g(b,o,s):
    q=sorted(glob.glob(b+f'/{o}/'+s));assert len(q)==1,q
    with h5py.File(q[0]) as z:return {k:z[k][()] for k in z}
def shp(t,orb,ld,h=1e-4):
    p=batman.TransitParams();p.t0=orb['t0_bmjd'];p.per=PER;p.a=orb['a_rs'];p.inc=orb['inc'];p.ecc=0.;p.w=90.;p.u=list(map(float,ld));p.limb_dark='quadratic';p.rp=orb['rp'];m=batman.TransitModel(p,t);T=m.light_curve(p);p.rp=orb['rp']+h;return T,(m.light_curve(p)-T)/((orb['rp']+h)**2-orb['rp']**2)
def ols(t,y,orb,ld):
    y=y/np.nanmedian(y);r=y-pd.Series(y).rolling(21,center=True,min_periods=1).median().values;k=np.nan_to_num(abs(r),nan=9e9)<5*1.4826*np.nanmedian(abs(r));T,D=shp(t,orb,ld);c=np.linalg.lstsq(np.stack([T,T*(t-t.mean()),D],1)[k],y[k],rcond=None)[0];return (c[2]/c[0]+orb['rp']**2)*1e6
def usable(t): return (t-t[0]>=87/86400)&np.logical_not((t>=SPOT[0])&(t<=SPOT[1]))
if __name__=='__main__':
    print('disk new csv/old csv'); st=np.load('/home/imalsky/VULCAN_Project/vulcan-retrieval/data/stellar/phoenix_bt_settl_m00.npz');h=fits.open(glob.glob(A0+'/exotedrf/secondpass/pipeline_outputs_directory/Stage3/*_box_spectra_fullres.fits')[0])
    for o in ('order1','order2'):
        k_=o[-1];print('\n############',o);TT={}
        for nm,b in (('old',A0),('new',B0)):
            for v in ('sci','pub'):
                t=post(b,None,o,var=v);E=np.loadtxt(b+f'/{o}/bins_{v}.txt');t['w']=E.mean(1);t['e']=.5*(t.dlo+t.dhi);assert len(t)==len(E)==t.ch.max()+1;TT[nm,v]=t
                print(nm,v,'n',len(t),'samples',t.n.unique(),'NaN',int(t.nan.sum()),'len/tau rp min %.1f, all min %.1f (%s ch %d)'%(t['rpN/tau'].min(),t['minN/tau'].min(),t.par[t['minN/tau'].idxmin()],t['minN/tau'].idxmin()),'half drift %.3f walkers %.3f'%(t.half.abs().max(),t.walkspread.max()),'err med %.1f asym %.3f'%(t.e.median(),(t.dhi/t.dlo-1).abs().max()))
                if v=='sci':
                    c=pd.read_csv(b+f'/spectrum/SOSS_ORDER{k_}_R100.csv',index_col=0);print('   csv: NaN',int(c.isna().sum().sum()),'rel diff',[round(float((c[x].values/t[y]-1).abs().max()),5) for x,y in (('rp/rs','rp'),('rp/rs_err_low','lo'),('rp/rs_err_hih','hi'))],'edges',np.allclose(E,c[['wave_low','wave_hig']],atol=1e-6))
                else:
                    P=pd.read_csv(R+f'records/published_spectra/pass_bar_references/HAT-P-12b/SOSS_order{k_}_Heinke.csv',index_col=0);j=[int(np.argmin(abs(P.wave_low-a)+abs(P.wave_hig-b_))) for a,b_ in E];P=P.iloc[j];assert np.allclose(E,P[['wave_low','wave_hig']],atol=1e-5);t['dp']=P['rp/rs'].values**2*1e6;t['ep']=P['rp/rs'].values*(P['rp/rs_err_low']+P['rp/rs_err_hih']).values*1e6
                    s,r=stat(t.w.values,t.d.values,t.e.values,t.dp.values,t.ep.values);r=np.asarray(r);print('   BAR',{k:round(float(x),3) for k,x in s.items()},'frac>2',(abs(r)>2).mean(),'ratio %.3f (from rp/rs err %.3f)'%(np.median(t.e/t.ep),np.median(.5*(t.lo+t.hi)/P['rp/rs_err_low'].values)),'max |r| %.2f'%abs(r).max())
        A,B=g(A0,o,'Stage3/*/*/*SpecData.h5'),g(B0,o,'Stage3/*/*/*SpecData.h5');raw=(.5*(h['Wave Low O'+k_].data[0]+h['Wave Up O'+k_].data[0]))[A['x'].astype(int)];print('columns',len(A['x']),'old minus exoTEDRF nm',np.abs(A['wave_1d']-raw).max()*1e3,'new-old nm',np.unique(((B['wave_1d']-A['wave_1d'])*1e3).round(4)),'dispersion nm',np.percentile(abs(np.diff(A['wave_1d'].astype(float)))*1e3,[0,50,100]).round(3))
        print('Stage 3 same',{k:bool(np.array_equal(A[k],B[k],equal_nan=A[k].dtype.kind=='f')) for k in A if k in B},set(A)^set(B));L4={}
        for v in ('sci','pub'):
            a,b=g(A0,o,f'Stage4_{v}/*/*/*SpecData.h5'),g(B0,o,f'Stage4_{v}/*/*/*SpecData.h5');ma,mb=[(z['optmask']!=0).reshape(len(z['time']),-1) for z in (a,b)];ca,cb=[set(map(int,z['x'][m.all(0)])) for z,m in ((a,ma),(b,mb))];a4,b4=g(A0,o,f'Stage4_{v}/*/*/*LCData.h5'),g(B0,o,f'Stage4_{v}/*/*/*LCData.h5');L4[v]=(a4,b4,ca,cb)
            print(v,'masked columns',sorted(ca)[:9],sorted(cb)[:9],'mask diffs',int((ma!=mb).sum()),'edges same',np.array_equal(a4['wave_low'],b4['wave_low']),'LC keys that differ',{k:float(np.nanmax(abs(a4[k].astype(float)-b4[k].astype(float)))) for k in a4 if a4[k].dtype.kind in 'fiu' and a4[k].shape==b4[k].shape and not np.array_equal(a4[k],b4[k],equal_nan=True)})
        if 1:  # samples, bitwise
            for v in ('sci','pub'):
                fa,fb=[{int(re.search(r'ch(\d+)\.h5',f)[1]):f for f in glob.glob(z+f'/{o}/Stage5_{v}/chunk*/**/S5_emcee_samples_ch*.h5',recursive=True)} for z in (A0,B0)];same=0;dx=[]
                for c in fa:
                    with h5py.File(fa[c]) as p,h5py.File(fb[c]) as q: eq=all(np.array_equal(p[k][()],q[k][()]) for k in p if k!='sample');same+=eq;dx+=[] if eq else [c]
                print(v,'channels with bitwise equal samples',same,'of',len(fa),'different files',all(fa[c]!=fb[c] for c in fa),'inode shared',sum(__import__('os').stat(fa[c]).st_ino==__import__('os').stat(fb[c]).st_ino for c in fa),'first different',dx[:8])
            fa,fb=[g(z,o,'Stage5_white/*/*/*samples_white.h5') for z in (A0,B0)];print('white samples equal',{k:bool(np.array_equal(fa[k],fb[k])) for k in fa})
        oa,ob=[json.load(open(z+'/orbit.json'))['detectors'][o] for z in (A0,B0)];print('white change in sigma',{q:round((ob['estimates'][q]['median']-oa['estimates'][q]['median'])/oa['estimates'][q]['err_hi'],3) for q in oa['estimates']},'chain/tau',oa['chain_over_tau'],ob['chain_over_tau'],'residual step',ob['residual_step'])
        f=B['optspec'].reshape(len(B['time']),-1);mk=(B['optmask']!=0).reshape(f.shape);tt=B['time'].astype(np.float64);use=usable(tt);f0=np.where(mk,np.nan,f).astype(float);oot=(abs(tt-ob['t0_bmjd'])*24>1.4);bs=np.nanmedian(f0[oot],0);W=B['wave_1d'].astype(float);sh=np.median(B['wave_1d']-A['wave_1d'])*1e3;gd=np.isfinite(bs)&(bs>0);wg=W[gd];gr=np.arange(.55,2.95,1e-4);sc=np.arange(-4,4.001,.02);hp=lambda y:np.log(y)-gf(np.log(y),12);Yf=np.clip(hp(bs[gd]),-.05,.05);rng=np.random.default_rng(1);print('oot',oot.sum(),'star: leftover shift nm (+ = new labels too blue)')
        win=((.87,2.75),(.87,1.35),(1.42,1.8),(1.95,2.6),(2.15,2.3),(2.3,2.6)) if k_=='1' else ((.62,.85),(.62,.70),(.70,.76),(.76,.85))
        for T_,lg in ((4650,4.6),(4400,4.5),(5000,4.5)):
            i,j=np.argmin(abs(st['teff_k']-T_)),np.argmin(abs(st['logg']-lg));md=gf(np.interp(gr,st['wl_um'],st['flux'][i,j]),8.);M=np.array([np.clip(hp(np.interp(wg+x*1e-3,gr,md)),-.05,.05) for x in sc]);out=[]
            def xc(q): y=Yf[q]-Yf[q].mean();m=M[:,q]-M[:,q].mean(1)[:,None];return m@y/np.sqrt((m*m).sum(1)*(y@y))
            for x0,x1 in win:
                q=np.flatnonzero((wg>x0)&(wg<x1));r=xc(q);bl=np.array_split(q,max(len(q)//25,2));bo=[sc[np.argmax(xc(np.concatenate([bl[u] for u in rng.integers(0,len(bl),len(bl))])))] for _ in range(100)];lo,hi=np.percentile(bo,[16,84]);out.append('%.2f-%.2f: %+.2f (%+.2f,%+.2f) r %.2f new %.2f old %.2f'%(x0,x1,sc[np.argmax(r)],lo,hi,r.max(),np.interp(0,sc,r),np.interp(-sh,sc,r)))
            print(float(st['teff_k'][i]),*out,sep='\n   ')
        def dep(c,orb,ld): y=f0[:,c];m=np.nanmedian(y,0);y=np.where(np.isnan(y),m*np.nanmedian(y/m,1)[:,None],y).sum(1);return ols(tt[use],y[use],orb,ld)
        def cols(V,l,u,masked): V=V.astype(np.float32);return np.flatnonzero((V>=np.float32(l))&(V<np.float32(u))&np.isin(B['x'],list(masked),invert=True))
        for v in L4:
            a4,b4,ca,cb=L4[v];p0,n=TT['old',v],TT['new',v];rows=[]
            for i in range(len(p0)):
                l,u,ld=b4['wave_low'][i],b4['wave_hi'][i],b4['exotic-ld_quad'][i];c1,c2=cols(A['wave_1d'],l,u,ca),cols(B['wave_1d'],l,u,cb);x=[]
                for q,orb,lda in ((a4,oa,a4['exotic-ld_quad'][i]),(b4,ob,ld)): tq=q['time'].astype(np.float64);y=np.where(q['mask'][i]!=0,np.nan,q['data'][i]).astype(float);k=usable(tq)&np.isfinite(y);x.append(ols(tq[k],y[k],orb,lda))
                r1=dep(c1,oa,a4['exotic-ld_quad'][i]);r2=dep(c2,ob,ld);r3=dep(c2,oa,ld);rows.append(dict(w=p0.w[i],n_old=len(c1),n_new=len(c2),swap=len(set(c1)^set(c2)),old=p0.d[i],new=n.d[i],chg=n.d[i]-p0.d[i],err=p0.e[i],er=n.e[i]/p0.e[i],pred=r2-r1,orbpart=r2-r3,lsq=x[1]-x[0],mc_lsq=n.d[i]-x[1]))
            d=pd.DataFrame(rows);d['nsig']=d.chg/d.err;d['res']=d.chg-d.pred;print(v,'bins',len(d),'with changed columns',int((d.swap>0).sum()),'chg rms %.1f mean %+.1f max %.1f max sigma %.2f'%(d.chg.std(),d.chg.mean(),d.chg.abs().max(),d.nsig.abs().max()),'| predicted rms %.1f mean %+.1f of which orbit %+.1f, residual rms %.1f max %.1f sigma %.2f, corr %.3f'%(d.pred.std(),d.pred.mean(),d.orbpart.mean(),d.res.std(),d.res.abs().max(),(d.res/d.err).abs().max(),d.chg.corr(d.pred)),'| chains minus own LSQ rms %.1f max %.2f sig'%(d.mc_lsq.std(),(d.mc_lsq/d.err).abs().max()),'| err ratio med %.3f min %.3f max %.3f'%(d.er.median(),d.er.min(),d.er.max()),'| slope of change %.2f ppm/um'%np.polyfit(d.w,d.chg,1,w=1/d.err)[0],'columns/bin',d.n_new.min(),d.n_new.max());print(d[(d.nsig.abs()>.6)|((d.res/d.err).abs()>.2)|((d.er-1).abs()>.06)].round(2).to_string())
            if v=='pub':
                m=[];   # margin: how far each edge is from the nearest column centre, before and after
                for V in (A['wave_1d'],B['wave_1d']): V=V.astype(float);e=np.r_[b4['wave_low'],b4['wave_hi']].astype(float);q=np.array([V[np.argmin(abs(V-x))]-x for x in e])*1e3;m.append(q)
                print('edge to nearest column centre nm: old min |.| %.3f, new min |.| %.3f'%(abs(m[0]).min(),abs(m[1]).min()),'sign of nearest: old',np.percentile(m[0],[0,50,100]).round(3),'new',np.percentile(m[1],[0,50,100]).round(3))
