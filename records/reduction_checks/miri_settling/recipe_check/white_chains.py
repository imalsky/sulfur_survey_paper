import glob, re, h5py, numpy as np, emcee
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_recipe/tree/data/inhouse_reductions/'
for V in ('HAT-P-12b','WASP-39b','WASP-80b','WASP-107b','HD209458b'):
    for f in sorted(glob.glob(R+V+'_MIRI_LRS/mirimage/Stage5_white*/**/S5_emcee_samples_*.h5',recursive=True)):
        nw=int(re.search(r'run_nwalkers\s+(\d+)',open(glob.glob(f.rsplit('/',1)[0]+'/*.ecf')[0]).read())[1])
        with h5py.File(f) as h:
            c={k:h[k][:].astype(float).reshape(-1,nw) for k in h if k!='sample'}
        print(V,f.split('mirimage/')[1][:22],' '.join('%s %.0f'%(k,len(v)/emcee.autocorr.integrated_time(v,tol=0)[0]) for k,v in c.items()))
        n=len(c['rp']); m=c['m']; d=c['rp']**2*1e6
        print('   ', n,'steps', nw,'walkers; m by quarter', np.round([np.median(q) for q in np.array_split(m,4)],2),'share m<-6',np.round([(q<-6).mean() for q in np.array_split(m,4)],2),'| depth',np.round([np.median(q) for q in np.array_split(d,4)]),'sd',np.round([q.std() for q in np.array_split(d,4)]),'| depth at m>-6 %.0f+-%.0f, below %.0f+-%.0f'%(d[m>-6].mean(),d[m>-6].std(),d[m<-6].mean(),d[m<-6].std()))
