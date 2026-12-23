import sys, numpy as np
O=sys.argv[1]
for v in ['wasp96b','toi1130b','wasp166b','wasp39b']:
    import glob
    f=[g for g in glob.glob(O+'/depth_change_*.csv') if v in g.lower().replace('-','').replace('_','')]
    d=np.genfromtxt(f[0],delimiter=',',names=True)
    d=d[np.isfinite(d['neighbour_ppm'])&(d['wl_lo']>1.02-1e-6)]
    with open(f'{O}/changes_{v}.csv','w') as o:
        o.write('group,wl_lo,wl_hi,dppm,escale\n')
        for r in d: o.write(f"NIRISS,{r['wl_lo']:.6f},{r['wl_hi']:.6f},{r['neighbour_ppm']:.3f},1\n")
    print(v,f[0].split('/')[-1],len(d),d['neighbour_ppm'].max())
