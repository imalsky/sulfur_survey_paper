"""Channel depths of the recipe's test copy against the production fit. recipe_vs_prod.py VISIT..."""
import sys, glob, csv, re
import numpy as np
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
def spec(root):
    out = {}
    for f in glob.glob(root + '/Stage5_sci/chunk*/**/*Table_Save_ch*.txt', recursive=True):
        rows = [l.split() for l in open(f) if l.strip()]
        h = [l for l in rows if 'wavelength' in l][0]; h = [c for c in h if c != '#']
        b = [l for l in rows if re.match(r'^[-\d.]+$', l[0])][0]
        out[round(float(b[h.index('wavelength')]), 4)] = None
    for f in glob.glob(root + '/Stage5_sci/chunk*/**/S5_emcee_fitparams_ch*.csv', recursive=True):
        tab = glob.glob(f.rsplit('/', 1)[0] + '/*Table_Save_' + re.search(r'ch\d+', f)[0] + '.txt')[0]
        rows = [l.split() for l in open(tab) if l.strip()]
        h = [c for c in [l for l in rows if 'wavelength' in l][0] if c != '#']; b = [l for l in rows if re.match(r'^[-\d.]+$', l[0])][0]
        w = round(float(b[h.index('wavelength')]), 4)
        for r in csv.DictReader(open(f)):
            if r['Parameter'].startswith('rp'):
                m = float(r['50th']); s = (float(r['84th']) - float(r['16th'])) / 2
                out[w] = (m * m * 1e6, 2 * m * s * 1e6)
    w = np.array(sorted(out)); return w, np.array([out[x] for x in w])
for V in sys.argv[1:]:
    q = '/data/inhouse_reductions/%s_MIRI_LRS/mirimage' % V
    w, a = spec(P + 'scratch/miri_recipe/tree' + q); w0, b = spec(P + q)
    assert len(w) == len(w0) and np.allclose(w, w0, atol=2e-3), (len(w), len(w0))
    k = (w >= 5) & (w <= 10); d = (a - b)[:, 0]
    c = np.polyfit(w[k], d[k], 1, w=1 / b[k, 1])
    print('%s: %d bins 5-10 um, change mean %+.0f rms about it %.0f ppm, slope %+.1f ppm/um; error median %.0f -> %.0f (ratio %.2f); rms change / old error %.2f' % (V, k.sum(), d[k].mean(), d[k].std(), c[0], np.median(b[k, 1]), np.median(a[k, 1]), np.median(a[k, 1] / b[k, 1]), (d[k] / b[k, 1]).std()))
    print('  ' + ' '.join('%.2f:%+.0f' % x for x in zip(w[k], d[k])))
