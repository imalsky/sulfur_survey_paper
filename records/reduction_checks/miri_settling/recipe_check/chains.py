"""Shortest chain, in autocorrelation times, of each parameter over a visit's channels in the recipe's test copy. chains.py VISIT..."""
import sys, glob, h5py, numpy as np, emcee, re
R = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_recipe/tree'
for V in sys.argv[1:]:
    top = R + '/data/inhouse_reductions/%s_MIRI_LRS/mirimage/Stage5_sci' % V; res = {}
    for f in sorted(glob.glob(top + '/chunk*/*/*/S5_emcee_samples_ch*.h5')):
        ecf = open(glob.glob(f.rsplit('/', 1)[0] + '/*.ecf')[0]).read(); nw = int(re.search(r'run_nwalkers\s+(\d+)', ecf)[1])
        with h5py.File(f) as h:
            for k in h:
                if k == 'sample': continue
                c = h[k][:].astype(float).reshape(-1, nw); res.setdefault(k, []).append(len(c) / emcee.autocorr.integrated_time(c, tol=0)[0])
    print(V, len(res['rp']), 'channels;', ', '.join('%s min %.0f median %.0f' % (k, min(v), np.median(v)) for k, v in res.items()))
