import glob, re, h5py, numpy as np
R='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_recipe/tree/data/inhouse_reductions/'
for V in ('HAT-P-12b','WASP-39b','WASP-80b','WASP-107b','HD209458b'):
    f=glob.glob(R+V+'_MIRI_LRS/mirimage/Stage5_white*/**/S5_emcee_samples_*.h5',recursive=True)[0]
    with h5py.File(f) as h: c={k:h[k][:].astype(float) for k in ('rp','t0','a','inc') if k in h}
    print(V,'white: second half minus first, in sigma, sd ratio:',' '.join('%s %+.2f x%.2f'%(k,(v[len(v)//2:].mean()-v[:len(v)//2].mean())/v.std(),v[len(v)//2:].std()/v[:len(v)//2].std()) for k,v in c.items()))
    D=[];S=[];M=[]
    for f in glob.glob(R+V+'_MIRI_LRS/mirimage/Stage5_sci/chunk*/*/*/S5_emcee_samples_ch*.h5'):
        with h5py.File(f) as h: v=h['rp'][:].astype(float); m=h['m'][:].astype(float)
        n=len(v)//2; D.append((v[n:].mean()-v[:n].mean())/v.std()); S.append(v[n:].std()/v[:n].std()); M.append((m[n:]<-6).mean()-(m[:n]<-6).mean())
    if D: print('   channels %d: depth halves differ rms %.2f max %.2f sigma; sd ratio %.2f-%.2f; share of short lengths moves at most %.2f'%(len(D),np.std(D),max(map(abs,D)),min(S),max(S),max(map(abs,M))))
