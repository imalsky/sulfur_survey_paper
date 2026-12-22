import pandas as pd, numpy as np, rb
m={'HAT-P-12b':'HAT-P-12b','WASP-39b':'WASP-39b','WASP-166b':'WASP-166b','WASP-96b':'WASP-96b','TOI-1130b':'TOI-1130b'}
for p in m:
    d=pd.read_csv(f'{rb.PAPER}/scratch/ld_grids/coeffs_{p}.csv')
    print(p, sorted(d['mode'].unique()), sorted(d[d['mode']=='SOSS1']['variant'].unique()))
    for o,mode in (('order1','SOSS1'),('order2','SOSS2')):
        if p=='WASP-166b' and o=='order2': continue
        v=rb.load(f'{p}_SOSS',o)
        for var in ['mps1','stagger','kurucz','mps2']:
            s=d[(d['mode']==mode)&(d['variant']==var)&(d['bin']>=0)].sort_values('bin')
            idx=[np.argmin(np.abs(s.lo_um.values-x)) for x in v['lo']]
            s=s.iloc[idx]
            ok=np.max(np.abs(s.lo_um.values-v['lo']))+np.max(np.abs(s.hi_um.values-v['hi']))
            u=s[['u1','u2']].values
            du=u-v['ld']
            print(' ',o,var,'edges match',ok,'mean u1,u2',u.mean(0).round(3),'minus prod: mean',du.mean(0).round(4),'max',np.abs(du).max(0).round(4))
