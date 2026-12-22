"""First-pass vs second-pass exoTEDRF box spectra (WASP-96b order 1): fixed-orbit per-bin depth and the in/out flux offsets."""
import os, sys, numpy as np
from astropy.io import fits
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import cmp_depth as C
R=C.R+'/data/inhouse_reductions/WASP-96b_SOSS/exotedrf/'
def get(p):
    h=fits.open(R+p+'/pipeline_outputs_directory/Stage3/WASP-96_box_spectra_fullres.fits')
    f=np.array(h['Flux O1'].data,dtype='<f8'); lo=np.array(h['Wave Low O1'].data,dtype='<f8'); up=np.array(h['Wave Up O1'].data,dtype='<f8'); t=np.array(h['Time'].data,dtype='<f8')
    return t,0.5*(lo[0]+up[0]),f
t1,w1,f1=get('firstpass'); t2,w2,f2=get('secondpass')
print('time units/ range',t1[0],t1[-1],t2[0],t2[-1]); 
ts=t2 if t2[0]<1e5 else t2-2400000.5
if ts[0]<1e4: print('time is not BMJD:',ts[0])
edges=np.arange(0.86,2.82,0.04); rows=[]
for lo,hi in zip(edges[:-1],edges[1:]):
    row=[0.5*(lo+hi)]
    for (t,w,f) in ((t1,w1,f1),(t2,w2,f2)):
        g=(w>=lo)&(w<hi)&np.all(np.isfinite(f),0)&np.all(f>0,0)
        fl=f[:,g].sum(1); er=np.full(len(fl),np.std(np.diff(fl))/np.sqrt(2))
        tt=t if t[0]>5e4 else t+0  # assume BMJD
        rp,erp,_=C.fit(tt,fl,er); row.append(rp**2*1e6)
    rows.append(row)
o=np.array(rows); d=o[:,1]-o[:,2]; lam=o[:,0]
for lo,hi in ((0.86,1.7),(1.7,2.82)):
    m=(lam>=lo)&(lam<hi); print('first - second pass depth %.2f-%.2f um: mean %.0f median %.0f rms %.0f n=%d'%(lo,hi,d[m].mean(),np.median(d[m]),d[m].std(),m.sum()))
print('slope ppm/um',np.polyfit(lam,d,1)[0])
sv=np.load(HERE+'/bgvar_depths.npy')   # col0 lam, col1 survey (second pass SpecData), col2 eureka_optspec
ds=o[:,2]-sv[:,1]; print('check: second-pass box (fits) minus survey SpecData depth: mean %.0f rms %.0f'%(ds.mean(),ds.std()))
dE=sv[:,2]-o[:,1]
for lo,hi in ((0.86,1.7),(1.7,2.82)):
    m=(lam>=lo)&(lam<hi); print('Eureka-alone minus FIRST pass %.2f-%.2f: mean %.0f ; minus second pass: mean %.0f'%(lo,hi,dE[m].mean(),(sv[m,2]-o[m,2]).mean()))
