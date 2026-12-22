import sys; sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/robustness/nirspec_a')
import rlib as L, numpy as np, pandas as pd
LD='/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ld_grids/'
def ld_table(planet, det, v):
    c=pd.read_csv(LD+f'coeffs_{planet}.csv')
    mode='G395M' if v['flux'].shape[0]==58 else 'G395H'
    seg=0 if (mode=='G395M' or det=='nrs1') else 1
    c=c[(c['mode']==mode)&(c['segment']==seg)&(c['bin']>=0)]
    out={}
    for var,g in c.groupby('variant'):
        g=g.sort_values('bin')
        if len(g)!=len(v['lo']) or not np.allclose(g['lo_um'],v['lo'],atol=2e-6) or not np.allclose(g['hi_um'],v['hi'],atol=2e-6):
            raise ValueError(f'{planet} {det} {var}: bins differ {len(g)} {len(v["lo"])}')
        out[var]=g[['u1','u2']].to_numpy()
    return out
if __name__=='__main__':
  for p,ds in [('WASP-39b',['nrs1','nrs2']),('HAT-P-26b',['nrs1','nrs2']),('TOI-1130b',['nrs1','nrs2']),('WASP-96b',['nrs1','nrs2']),('HAT-P-12b',['nrs1']),('WASP-166b',['nrs1'])]:
    for d in ds:
        v=L.load_visit(p,d)
        try: t=ld_table(p,d,v)
        except Exception as e: print(p,d,'ERR',e); continue
        pr=v['ld']
        print(p,d,'prod-mps1tri u1 %.4f u2 %.4f (mean abs)'%tuple(abs(pr-t['mps1_tri']).mean(0)),
          ' | stagger-mps1tri %.3f %.3f'%tuple((t['stagger']-t['mps1_tri']).mean(0)),' kurucz_tri %.3f %.3f'%tuple((t['kurucz_tri']-t['mps1_tri']).mean(0)),' mps2_tri %.3f %.3f'%tuple((t['mps2_tri']-t['mps1_tri']).mean(0)))
