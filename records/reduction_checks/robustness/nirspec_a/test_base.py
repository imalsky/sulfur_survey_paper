import sys, numpy as np, time
sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a')
import rlib as L
for t,d in [('WASP-39b','nrs1'),('WASP-96b','nrs2'),('HAT-P-12b','nrs1')]:
    v=L.load_visit(t,d)
    t0=time.time()
    r=L.fit_all(v,steps=v['step_times'])
    dd=(r['depth']-v['prod_depth'])*1e6
    print(t,d,'steps',v['step_times'],'clip',v['clip'],'%.1fs'%(time.time()-t0))
    print(' delta vs prod: mean %.1f rms-about-mean %.1f max %.1f ppm; err ratio lsq/prod median %.3f'%(dd.mean(),dd.std(),abs(dd-dd.mean()).max(),np.median(r['err']/v['prod_err'])))
