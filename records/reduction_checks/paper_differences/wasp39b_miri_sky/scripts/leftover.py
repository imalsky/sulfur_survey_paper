"""Leftover under the trace for each geometry, from each blank; sizes in ppm of depth."""
import warnings; warnings.filterwarnings('ignore')
from lib import *
from astropy.io import fits
X=np.load(R/'cube.npy',mmap_mode='r'); med=np.nanmedian(X[300:],0); np.save(R/'med.npy',med)
# orientation and scale: the check's own rate image of the star visit and of obs 2 against Eureka! Stage 2 products
with np.load(glob.glob(OUT+'jw02783001001*seg005.npz')[0]) as z: q=z['mean'][140:394]/z['flat'][140:394]
m5=np.nanmedian(X[198*4:198*5],0); g=np.isfinite(q)&np.isfinite(m5); g[:,:10]=0; print('check rate image / our calints, seg 5: median %.5f MAD %.5f'%(np.median((q/m5)[g]),1.48*np.median(abs((q/m5)[g]-np.median((q/m5)[g])))))
f=glob.glob(str(W.parent/'overnight/w39bg/sky/data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage2/*/jw02783002001_03103*calints.fits'))[0]
with fits.open(f) as h: o2=np.nanmean(np.where(h['DQ'].data&1,np.nan,h['SCI'].data),0)[140:394]; hd=h[0].header; print('obs2:',hd['DATE-BEG'],hd['NGROUPS'],hd['NINTS'],hd['SUBARRAY'])
b2,_=blank('jw02783002001'); g=np.isfinite(b2)&np.isfinite(o2); g[:,:10]=0; print('obs2 check image / Stage 2 product: median %.5f MAD %.5f'%(np.median((b2/o2)[g]),1.48*np.median(abs((b2/o2)[g]-np.median((b2/o2)[g])))))
# trace centre per row
d=med-np.nanmean(med[:,np.r_[11:25,48:60]],1)[:,None]; c=np.arange(31,42); y=np.nan_to_num(np.clip(d[:,31:42],0,None)); cen=(y*c).sum(1)/y.sum(1); k=np.polyfit(np.arange(254),cen,4,w=(WR<9.5)*1.+.05); cen=np.polyval(k,np.arange(254)); print('trace centre at 5.5,7,8.5,10 um',[round(float(cen[np.nanargmin(abs(WR-u))]),2) for u in(5.5,7,8.5,10)])
D=.0211; S={}; TAGS=sorted(set(LONG+CODE))
for G in geos():
    m=med if G.flat else med*FLAT; G.setup(m,cen); F,B=G.extract(m); N=G.w.sum(1)
    for tag in TAGS: S[G.name,tag]=G.excess(blank(tag,G.flat)[0])
    print('\n==',G.name,'effective pixels',[round(float(np.nanmedian(N[rows(*b)])),2) for b in BANDS],'flat' if G.flat else 'no flat')
    print('  sky per pixel over star flux',[round(float(np.nansum(B[rows(*b)])/np.nansum(F[rows(*b)])),4) for b in BANDS])
    out={}
    for tag in TAGS:
        K=S[G.name,tag]*B; v=[1e6*D*np.nansum(K[rows(*b)])/np.nansum((F-K)[rows(*b)]) for b in BANDS]
        e=[100*np.nansum(K[rows(*b)])/np.nansum((N*B)[rows(*b)]) for b in BANDS]; out[tag]=v; print('  %s %3d groups, excess %% of sky:'%(tag,blank(tag)[1]),' '.join('%+.2f'%q for q in e),'| ppm',' '.join('%4.0f'%q for q in v))
    for lab,s in(('long 9',LONG),('long 8 without obs 2',[t for t in LONG if t!='jw02783002001']),('obs 2 alone',['jw02783002001']),("code's 7",CODE)):
        a=np.array([out[t] for t in s]); print('  %-22s'%lab,'mean',' '.join('%4.0f'%q for q in a.mean(0)),'| median',' '.join('%4.0f'%q for q in np.median(a,0)),'| sd',' '.join('%3.0f'%q for q in a.std(0,ddof=1)) if len(a)>1 else '')
    np.savez(R/f'geo_{G.name[:3]}.npz',w=G.w,cen=cen,F=F,B=B,**{t:S[G.name,t] for t in TAGS})
