from red2 import *
import pandas as pd
RAW=R+'records/published_spectra/raw/';np.set_printoptions(linewidth=200,precision=3,suppress=True)
Z,Y,E,com,cw=pickle.load(open('/scratch/imalsky/tmp_redend/red4.pkl','rb'))
print('== form of the map: residual (nm, max) of polynomials in column / of column as polynomial in wavelength (pixels, max)')
x=X[4:2044];u=(x-1024)/1024;m=MAP[4:2044];l=(m-1.85)/1
for d in range(1,8): print(d,'%.4f nm'%(abs(m-np.polyval(np.polyfit(u,m,d),u)).max()*1e3),'| %.4f px'%abs(x-np.polyval(np.polyfit(l,x,d),l)).max())
cs=np.interp(MAP,cw,com)
def against(w,lab):
    """w: label array, sorted by column descending or ascending; find integer column offset and constant that match the map or PASTASOSS"""
    w=np.sort(np.asarray(w,float));w=w[np.isfinite(w)&(w>.86)&(w<2.8)];o=[]
    for nm,L in [('CRDS map',MAP)]+[('PASTASOSS %.2f'%p,past(X,p)) for p in np.arange(245.70,245.95,.04)]:
        L=np.sort(L);best=None
        for s in np.arange(-4e-3,4e-3,2e-5):
            j=np.clip(np.searchsorted(L,w-s),1,2047);d=np.minimum(abs(L[j]-(w-s)),abs(L[j-1]-(w-s)));v=np.median(d)
            if best is None or v<best[0]: best=(v,s,np.percentile(d,95))
        o.append((best[0]*1e3,best[2]*1e3,best[1]*1e3,nm))
    o.sort();print('  %-34s n %d'%(lab,len(w)),'; '.join('%s: median miss %.3f, 95%% %.3f, const %+.2f nm'%(q[3],q[0],q[1],q[2]) for q in [o[0]]+[z for z in o if z[3]=='CRDS map'][:1]))
print('== whose labels: nearest-column miss (0.25 nm = random)')
f=glob.glob(RAW+'zenodo_14193061*/unpacked/Data_reduction_exoTEDRF*/*/WASP-17b*pixel.csv')[0];d=pd.read_csv(f,comment='#');print(list(d.columns)[:6]);k=[c for c in d.columns if 'wave' in c.lower() and 'err' not in c.lower() and 'width' not in c.lower()][0];against(d[k],'WASP-17b supreme-SPOON pixel')
f=glob.glob(RAW+'zenodo_14193061*/unpacked/Data_reduction_Ahsoka/*/Ahsoka_Transmission_Spectra/*order1_LDfitPixelLevel*')[0];against(np.loadtxt(f)[:,0],'WASP-17b Ahsoka pixel')
Q=RAW+'zenodo_7709712_WASP-39b_SOSS_ERS/unpacked/zenodo_upload/zenodo_upload/'
for f in sorted(glob.glob(Q+'4_TRANSMISSION_SPECTRA/*pixel_order_1.h5')):
    with h5py.File(f) as h:
        ks=[];h.visititems(lambda n,o:ks.append(n) if hasattr(o,'shape') else None);a=[n for n in ks if 'wave' in n.lower() and 'err' not in n.lower() and 'low' not in n.lower() and 'upp' not in n.lower()];against(np.ravel(h[a[0]][()]),f.split('/')[-1][:30]+' '+a[0])
print(open(Q+'2_STELLAR_SPECTRA/2.2_EXAMPLE_STELLAR_SPECTRA/README.txt').read()[:900])
print('== WASP-39b stellar spectra of the ERS pipelines against the solar atlas (velocity -29.6 km/s removed): leftover per window after a constant');ms=np.interp(gr/(1-29.6/C),gr,prep(HS));W3=((.87,1.0),(1.0,1.2),(1.2,1.35),(1.42,1.6),(1.6,1.78),(2.14,2.29),(2.3,2.45),(2.43,2.62));print('                         ',W3)
for f in sorted(glob.glob(Q+'2_STELLAR_SPECTRA/2.2_EXAMPLE_STELLAR_SPECTRA/*.npy')):
    try:
        a=np.load(f,allow_pickle=True);a=a.item() if a.dtype==object and a.shape==() else a
        if isinstance(a,dict): print(f.split('/')[-1],{k:np.shape(v) for k,v in a.items()});vals=list(a.values());w,F=[np.ravel(v).astype(float) for v in vals[:2]]
        else:
            a=np.asarray(a)
            if a.dtype==object: a=np.asarray(a[0],float)
            while a.ndim>2: a=a[0]
            a=a if a.shape[0]<a.shape[1] else a.T;w,F=a[0].astype(float),a[1].astype(float)
        g=np.isfinite(w)&np.isfinite(F)&(F>0);w,F=w[g],F[g];i=np.argsort(-w);w,F=w[i],F[i];k=(w>.85)&(w<2.83);w,F=w[k],F[k]
        q=left(w,F,ms,((.95,1.35),(1.42,1.78)));c=np.average(q[:,0],weights=q[:,1]**-2.);r=left(w+c*1e-3,F,ms,W3,nb=30);show(f.split('/')[-1][:12]+' c=%+.2f n%d'%(c,len(w)),r)
    except Exception as ex: print(f.split('/')[-1],'failed',repr(ex)[:150])
print('== bin edges of published binned spectra');
for t,fn in (('TOI-1130b','SOSS_order1_Barat'),('WASP-96b','SOSS_order1_Radica'),('HAT-P-12b','SOSS_order1_Heinke'),('WASP-107b','SOSS_order1_Krishnamurthy'),('WASP-39b','SOSS_order1_Carter')):
    P=pd.read_csv(R+f'records/published_spectra/pass_bar_references/{t}/{fn}.csv',index_col=0);against(P.wave,t+' '+fn[12:]+' centres');dl=np.diff(P.wave);print('      bin width in map columns: first, middle, last', [round(float(np.interp(P.wave_low.iloc[i],MAP[::-1],X[::-1])-np.interp(P.wave_hig.iloc[i],MAP[::-1],X[::-1])),2) for i in (1,len(P)//2,-2)])
