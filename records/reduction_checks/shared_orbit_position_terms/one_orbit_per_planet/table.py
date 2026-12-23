import glob, pandas as pd, numpy as np
d=pd.concat([pd.read_csv(f) for f in glob.glob('depth_error/*.csv')])
rms=lambda x: np.sqrt((x**2).mean())
pd.set_option('display.width',200,'display.max_rows',200)
for ld in ('wrong','right'):
    for q in ('mean','slope'):
        t=d[d.ld==ld].groupby(['planet','visit','det','rule'])[q].agg(rms).unstack()[['visit','planet','planet_no_order2']]
        if ld=='wrong': print('== rms error',q); print(t.round(1).to_string())
        t=t[t.index.get_level_values('det')!='order2']; r=np.log(t.div(t['visit'],axis=0))
        rng=np.random.default_rng(0); P=r.index.get_level_values(0).to_numpy(); u=np.unique(P)
        for k in ('planet','planet_no_order2'):
            bs=[np.exp(np.concatenate([r[k].to_numpy()[P==p] for p in rng.choice(u,len(u))]).mean()) for _ in range(2000)]
            print(ld,q,k,'ratio to per-visit %.3f (planets resampled 95%% %.2f-%.2f)'%(np.exp(r[k].mean()),*np.percentile(bs,[2.5,97.5])),'better/worse by >10%:',int((r[k]<np.log(.9)).sum()),int((r[k]>np.log(1.1)).sum()),'of',len(r), '| pooled rms ppm', round(rms(t.visit),1), round(rms(t[k]),1))
print(d.groupby('planet').n.max())
