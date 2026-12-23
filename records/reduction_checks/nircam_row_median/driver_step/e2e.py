import sys,os,glob,json
C='/home/imalsky/VULCAN_Project/sulfur_survey_paper/';W=C+'scratch/new_spectra_check/rows/'
sys.path.insert(0,C+'code/reduction_pipeline')
from pathlib import Path
import numpy as np
from astropy.io import fits
import reduce as RD
def main():
    t,arm=sys.argv[1:3]                       # arm: prep, product, record, none
    RD.PRODUCTS=Path(W+'prod_'+('prep' if arm=='prep' else arm));top=RD.PRODUCTS/t
    os.environ['OMP_NUM_THREADS']='1'
    if arm=='prep':
        (top/'uncal').mkdir(parents=True)
        src=sorted(glob.glob(C+'data/inhouse_reductions/'+t+'/uncal/*nrcalong_uncal.fits'))[:2]
        for f in src:
            with fits.open(f) as h:
                s=h[0].header['INTSTART'];n=8;h['SCI'].data=h['SCI'].data[:n].copy();h[0].header['INTEND']=s+n-1
                if 'ZEROFRAME' in h:h['ZEROFRAME'].data=h['ZEROFRAME'].data[:n].copy()
                r=h['INT_TIMES'].data;h['INT_TIMES'].data=r[(r['integration_number']>=s)&(r['integration_number']<s+n)]
                h.writeto(top/'uncal'/os.path.basename(f))
        RD.run_stage(t,'nrcalong',1);RD.run_stage(t,'nrcalong',2);sys.exit()
    (top/'nrcalong').mkdir(parents=True);os.symlink(W+'prod_prep/'+t+'/nrcalong/Stage2',top/'nrcalong/Stage2')
    from eureka.S3_data_reduction import nircam,background,s3_reduce,bright2flux
    from eureka.lib import util
    s=RD.load_settings(t,'nrcalong');E=[];raw=nircam.read
    def rd(f,d,m,l):
        out=raw(f,d,m,l);E.append(('raw read',os.path.basename(f)[:34],out[0].flux.shape,str(out[0].flux.dtype)));return out
    nircam.read=rd
    import nircam_rows
    if arm!='product':
        nircam_rows.repair_row_noise=lambda u:None          # run_stage imports the name at call time
    if arm=='record':
        src=open(C+'records/reduction_checks/nircam_row_median/scripts/s3arm2.py').read();a=src.index('def patch_rowb');b=src.index('def patch_rowa_mask');ns={"np":np};exec(src[a:b],ns);ns["patch_rowb"](*s['unlit_columns'])
    for mod,nm in ((util,'trim'),(util,'check_nans'),(background,'BGsubtraction'),(bright2flux,'convert_to_e'),(bright2flux,'dn2electrons'),(nircam,'clean_median_flux'),(nircam,'flag_bg')):
        f0=getattr(mod,nm)
        def w(*a,_f=f0,_n=nm,**k):
            x=a[0].flux if hasattr(a[0],'flux') else None
            E.append((_n,)+((x.shape,str(x.dtype),x.attrs.get('flux_units'),round(float(np.nanstd(np.nanmedian(np.asarray(x.values),2))),4)) if x is not None else (k.get('name'),)))
            if _n=='trim': np.save(W+f'pre_{t}_{arm}.npy',a[0].flux.values);np.save(W+f'dq_{t}.npy',a[0].dq.values);np.save(W+f'err_{t}_{arm}.npy',np.stack([a[0].err.values,a[0].v0.values]))
            return _f(*a,**k)
        setattr(mod,nm,w)
    import inspect;print('reader at the call is patched:',s3_reduce.__name__,'inst.read looked up as nircam.read at run time; module id same',sys.modules['eureka.S3_data_reduction.nircam'] is nircam)
    RD.run_stage(t,'nrcalong',3)
    for e in E: print('EVENT',e)
    print('ywindow',s['ywindow'],'xwindow',s['xwindow'],'unlit',s['unlit_columns'],'ncpu',s['ncpu'],glob.glob(str(top/'nrcalong/Stage3/*/STAGE3_COMPLETE')) and open(glob.glob(str(top/'nrcalong/Stage3/*/STAGE3_COMPLETE'))[0]).read()[:300])
if __name__=="__main__": main()
