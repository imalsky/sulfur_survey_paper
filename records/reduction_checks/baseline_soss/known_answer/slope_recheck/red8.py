# HAT-P-12b in the red-end comparison (held out of the common curve), and the degree-6 correction on its new order 1 R=100 bins
import sys;sys.dont_write_bytecode=True;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/new_spectra_check')
from h12 import *
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
MAP=fits.getdata('/scratch/imalsky/crds_cache/references/jwst/niriss/jwst_niriss_wavemap_0022.fits',1)[20:-20,20:-20].mean(0).astype(float);X=np.arange(2048);C=299792.458
co=np.polyval([4.072,5.684,-10.781,-4.799,6.218,.052,-.238],(X-1024)/1024);co[MAP>2.62]=co[np.argmin(abs(MAP-2.62))];co[MAP<.86]=co[np.argmin(abs(MAP-.86))]
f=glob.glob(A0+'/exotedrf/secondpass/pipeline_outputs_directory/Stage3/*_box_spectra_fullres.fits')[0];h=fits.open(f);w=.5*(h['Wave Low O1'].data[0]+h['Wave Up O1'].data[0]).astype(float);F=np.nanmedian(h['Flux O1'].data[10:90],0).astype(float);F[:5]=np.nan;F[2043:]=np.nan
print('exoTEDRF label minus map nm',np.nanmedian(w-MAP)*1e3,'spread',np.nanstd(w-MAP)*1e3)
r,d=np.radians([209.3886,43.4933]);v=get_body_barycentric_posvel('earth',Time(60115.45,format='mjd'))[1].xyz.to('km/s').value*1.01;vd=-40.5-v@[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)];print('velocity on detector (Earth velocity x 1.01, star -40.5) %+.1f km/s'%vd)
gr=np.arange(.8,2.9,1e-4);sc=np.arange(-4,4.001,.02);P=A0+'/exotedrf/secondpass/pipeline_outputs_directory/Stage3/phoenix_models/'
def rebin(w,y): c=np.concatenate([[0],np.cumsum(.5*(y[1:]+y[:-1])*np.diff(w))]);return np.diff(np.interp(np.r_[gr-5e-5,gr[-1]+5e-5],w,c))/1e-4
W=fits.getdata(P+'WAVE_PHOENIX-ACES-AGSS-COND-2011.fits')/1e4;k=(W>.78)&(W<2.95);st=np.load('/home/imalsky/VULCAN_Project/vulcan-retrieval/data/stellar/phoenix_bt_settl_m00.npz')
TM={'PHOENIX-ACES 4700/4.5':rebin(W[k],fits.getdata(P+'lte04700-4.50-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits').astype(float)[k]),'BT-Settl 4600/4.5':np.interp(gr,st['wl_um'],st['flux'][np.argmin(abs(st['teff_k']-4650)),np.argmin(abs(st['logg']-4.6))])}
def left(lab,F,m,wins,nb=40):
    q=np.isfinite(F)&(F>0);l=lab[q][::-1];y=np.log(F[q][::-1]);hp=lambda z:z-gf(z,12);cl=lambda z:np.clip(z,-.05,.05);Y=cl(hp(y));M=np.array([cl(hp(np.log(np.interp(l+s*1e-3,gr,m)))) for s in sc]);rng=np.random.default_rng(1);o=[]
    def xc(q): a=Y[q]-Y[q].mean();c=M[:,q]-M[:,q].mean(1)[:,None];return c@a/np.sqrt((c*c).sum(1)*(a@a))
    for a,b in wins:
        q=np.flatnonzero((l>a)&(l<b));r=xc(q);i=int(np.argmax(r));bl=np.array_split(q,max(len(q)//20,3));B=[sc[np.argmax(xc(np.concatenate([bl[u] for u in rng.integers(0,len(bl),len(bl))])))] for _ in range(nb)];lo,hi=np.percentile(B,[16,84]);o.append((sc[i],max((hi-lo)/2,.05),r[i]))
    return np.array(o)
ED=np.r_[.86,.93,1.0,1.08,1.16,1.24,1.34,1.44,1.54,1.64,1.74,1.80];W2=[(a,b) for a,b in zip(ED[:-1],ED[1:])]+[(1.95,2.05),(2.05,2.14),(2.14,2.22),(2.22,2.29),(2.29,2.36),(2.36,2.43),(2.43,2.52),(2.52,2.62)];cw=np.array([(a+b)/2 for a,b in W2]);com=np.array([-.11,-.22,-.09,-.02,.15,.31,.37,.18,-.06,-.10,-.21,-.10,.31,.51,.89,1.10,1.30,1.39,1.24]);o=[]
for n,m in TM.items():
    m=np.interp(gr/(1+vd/C),gr,gf(m,8.));q=left(MAP,F,m,((.95,1.35),(1.42,1.78)));c=np.average(q[:,0],weights=q[:,1]**-2.);a=left(MAP+c*1e-3,F,m,W2);a[:,0]+=c;o.append(a);print(n,'constant %+.2f'%c,'r',a[:,2].round(2))
o=np.array(o);y=np.average(o[:,:,0],axis=0,weights=o[:,:,1]**-2.);e=o[:,:,1].min(0);b=cw<1.8;c=np.average(y[b],weights=e[b]**-2.);D=y-c;print('visit constant to add to the map %+.2f nm; new installed label minus map %+.2f'%(c,np.nanmedian(w-MAP)*1e3-.3804))
print('um, HAT-P-12b, err, five-star value\n'+'\n'.join('%.3f %+.2f %.2f %+.2f'%z for z in zip(cw,D,e,com)))
s=D-com;s-=np.average(s,weights=e**-2.);R_=cw>2.14;print('held-out rms nm, all / >2.14: no correction %.3f / %.3f, five-star curve %.3f / %.3f, mean red leftover after curve %+.2f'%((D-np.average(D,weights=e**-2.)).std(),np.sqrt((D[R_]**2).mean()),s.std(),np.sqrt((s[R_]**2).mean()),s[R_].mean()))
# R=100 effect
o='order1';B=g(B0,o,'Stage3/*/*/*SpecData.h5');b4=g(B0,o,'Stage4_sci/*/*/*LCData.h5');ob=json.load(open(B0+'/orbit.json'))['detectors'][o];n=post(B0,None,o);e=(.5*(n.dlo+n.dhi)).values;x=B['x'].astype(int);V=B['wave_1d'].astype(float);Vn=V+co[x]*1e-3;t=B['time'].astype(np.float64);use=usable(t);f0=np.where((B['optmask']!=0).reshape(len(t),-1),np.nan,B['optspec'].reshape(len(t),-1)).astype(float)
def dep(c,ld): z=f0[:,c];m=np.nanmedian(z,0);z=np.where(np.isnan(z),m*np.nanmedian(z/m,1)[:,None],z).sum(1);return ols(t[use],z[use],ob,ld)
r=[]
for i,(a,b) in enumerate(zip(b4['wave_low'],b4['wave_hi'])): c1,c2=[np.flatnonzero((v>=a)&(v<b)&(x!=150)) for v in (V,Vn)];ld=b4['exotic-ld_quad'][i];r.append((.5*(a+b),dep(c2,ld)-dep(c1,ld),e[i],len(set(c1)^set(c2))))
r=np.array(r);z=r[:,1]/r[:,2];q=r[:,0]>2.14;j=np.argmax(abs(z));print('degree-6 on R=100: bins with changed columns %d of %d; <2.14 rms %.0f max %.2f sigma; >2.14 rms %.0f mean %+.1f max %.0f ppm max %.2f sigma; largest %+.2f sigma (%+.0f ppm) at %.3f um; bins over 1 sigma %d'%((r[:,3]>0).sum(),len(r),r[~q,1].std() if False else r[np.logical_not(q),1].std(),abs(z[np.logical_not(q)]).max(),r[q,1].std(),r[q,1].mean(),abs(r[q,1]).max(),abs(z[q]).max(),z[j],r[j,1],r[j,0],(abs(z)>1).sum()))
# white limb darkening: does the light curve prefer free LD?
from scipy.optimize import least_squares
W_=(V>.85)&(V<2.81)&(x!=150);yy=np.nansum(np.where(np.isnan(f0),np.nanmedian(f0,0),f0)[:,W_],1)[use];yy/=np.median(yy);tt=t[use];tc=tt-tt.mean();S4=b4['exotic-ld_quad_white'];S4=np.ravel(S4)[:2]
def go(u):
    def res(v):
        p=batman.TransitParams();p.t0=v[0];p.per=PER;p.a=v[1];p.inc=np.degrees(np.arccos(v[2]/v[1]));p.ecc=0.;p.w=90.;p.u=list(u if u is not None else v[4:6]);p.limb_dark='quadratic';p.rp=v[3];m=batman.TransitModel(p,tt).light_curve(p);Xm=np.stack([m,m*tc],1);return (yy-Xm@np.linalg.lstsq(Xm,yy,rcond=None)[0])*1e4
    s=least_squares(res,[60115.44795,11.69,.24,.1374]+([] if u is not None else [.35,.03]),x_scale=[1e-4,.05,.02,1e-3]+([] if u is not None else [.1,.1]));return s
a,b_=go(None),go(S4);print('order 1 white: our fixed LD',S4.round(3),'b %.3f rms %.1f ppm; free LD'%(b_.x[2],b_.fun.std()*100),a.x[4:6].round(3),'b %.3f rms %.1f ppm; delta chi2 with errors scaled to the free fit %.1f for 2 parameters'%(a.x[2],a.fun.std()*100,((b_.fun**2).sum()/(a.fun**2).sum()-1)*(len(tt)-8)))
