import pandas as pd, numpy as np, rb
d=pd.read_csv(f'{rb.PAPER}/scratch/ld_grids/coeffs_WASP-96b.csv')
s=d[(d['mode']=='SOSS1')&(d['variant']=='mps1')&(d['bin']>=0)].sort_values('bin')
v=rb.load('WASP-96b_SOSS','order1')
print(s[['bin','lo_um','hi_um']].head(3).values, s[['bin','lo_um','hi_um']].tail(3).values)
print(v['lo'][:3],v['hi'][:3],v['lo'][-3:],v['hi'][-3:])
idx=[np.argmin(np.abs(s.lo_um.values-x)) for x in v['lo']]
dl=np.abs(s.lo_um.values[idx]-v['lo']); print(np.argsort(-dl)[:5], np.sort(dl)[::-1][:5])
