import sys, numpy as np, rb, orb
for t in ["HAT-P-12b_SOSS","WASP-39b_SOSS","WASP-166b_SOSS","WASP-96b_SOSS","TOI-1130b_SOSS","WASP-107b_SOSS"]:
    orders=["order1"] if t.startswith("WASP-166") else ["order1","order2"]
    vs=[rb.load(t,o) for o in orders]
    for v in vs:
        w=orb.white_fit([v])
        p=v['orbit']
        print(t,v['order'],'prod t0 %.6f a %.3f inc %.3f b %.3f | lsq dt0 %+.2f s a %.3f inc %.3f b %.3f'%(p['t0'],p['a'],p['inc'],p['a']*np.cos(np.radians(p['inc'])),(w['t0']-p['t0'])*86400,w['a'],w['inc'],w['a']*np.cos(np.radians(w['inc']))))
    if len(vs)==2:
        w=orb.white_fit(vs); print('  joint t0 %.6f a %.3f inc %.3f b %.3f'%(w['t0'],w['a'],w['inc'],w['a']*np.cos(np.radians(w['inc']))))
    al,il=orb.literature(t.replace('_SOSS',''))
    print('  lit a %.3f inc %.3f b %.3f'%(al,il,al*np.cos(np.radians(il))))
    pb=orb.posterior_b_orbits(vs[0]); print('  post b',pb['b_16_84'],pb['bm']['a'],pb['bp']['a'])
