"""Shift of C/O, O/H and S/O when the MIRI spectrum moves from production to the recipe's fit, by reweighting. abund.py NAME..."""
import os, sys, shutil, warnings
from argparse import Namespace
from pathlib import Path
warnings.filterwarnings('ignore')
V = '/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks'; A = Path('/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_abund')
sys.dont_write_bytecode = True; sys.path[:0] = [V, '/scratch/imalsky/miri_method/arms']
import numpy as np, spotcube, spots as S
from correct import smooth
sys.argv, names = sys.argv[:1], sys.argv[1:]
from recipe_vs_prod import spec, P
LAB = {'wasp39b': 'WASP-39b', 'hatp12b': 'HAT-P-12b', 'wasp107b': 'WASP-107b', 'wasp80b': 'WASP-80b', 'hd209458b': 'HD209458b'}
def spectra(key):
    q = 'data/inhouse_reductions/%s_MIRI_LRS/mirimage' % LAB[key]
    w, a = spec(P + 'scratch/miri_recipe/tree/' + q); _, b = spec(P + q); out = A / 'new' / key
    shutil.copytree(Path(V) / 'newdata_final' / key, out, dirs_exist_ok=True)
    f = Path(V) / 'newdata_final' / key / 'MIRI.csv'; t = np.loadtxt(f, delimiter=',', skiprows=1); head = open(f).readline().strip()
    d = t[:, 4] ** 2; e = t[:, 4] * (t[:, 5] + t[:, 6]); i = np.array([np.argmin(abs(w - x)) for x in t[:, 1]]); assert np.allclose(w[i], t[:, 1], atol=6e-3)
    d2 = d + (a - b)[i, 0] * 1e-6; e2 = e * a[i, 1] / b[i, 1]; r = d2 ** .5; er = e2 / (2 * r)
    np.savetxt(out / 'MIRI.csv', np.column_stack([t[:, 0], t[:, 1], t[:, 2], t[:, 3], r, er, er]), delimiter=',', header=head, comments='')
    print('%s: errors in the fit %.0f -> %.0f ppm; production spectrum here minus current fit: rms %.1f ppm' % (key, np.median(e) * 1e6, np.median(e2) * 1e6, (d * 1e6 - b[i, 0]).std()))
def weights(name, data):
    run, old = spotcube.load(name, Namespace(data=data, add=[], soss=False))
    if run.names[0] == 'p0':
        z = np.load(S.HERE / 'runs' / name / 'spectra.npz'); run.th, run.names = z['theta'], [str(k) for k in z['names']]
    base = run.fixed(np.ones(len(run.d))); ok = np.isfinite(base - old); lw, k = smooth((np.log(run.iw) + base - old)[ok]); w = np.zeros(len(ok)); w[ok] = np.exp(lw)
    t = [run.group_terms(g, np.ones((run.g == g).sum()), np.zeros(len(run.mu))) for g in run.groups]; dx = sum(j[1] for j in t) / sum(j[2] for j in t)
    c = np.stack([rr - 2 * rt * dx + tt * dx ** 2 for rr, rt, tt, _ in t], 1); i = np.nanargmin(c.sum(1)); m = run.groups.index('MIRI')
    return run, w / w.sum(), k, c[i, m], int((np.isfinite(run.sig) & (run.g == 'MIRI')).sum())
for name in names:
    key = name.split('_')[0]; spectra(key)
    r, w0, k0, c0, n = weights(name, Path(V) / 'newdata_final'); _, w1, k1, c1, _ = weights(name, A / 'new')
    o = []
    for lab in ('O/H', 'C/O', 'S/O'):
        v = r.th[:, r.names.index(S.PAR[lab])]; a = w0 @ v; s = (w0 @ (v - a) ** 2) ** .5; b = w1 @ v; o.append('%s %+.2f (width x%.2f)' % (lab, (b - a) / s, (w1 @ (v - b) ** 2) ** .5 / s))
    print('%s: ESS %.0f -> %.0f, k %.2f %.2f, MIRI chi2 of best row %.1f -> %.1f / %d | %s' % (name, 1 / (w0 ** 2).sum(), 1 / (w1 ** 2).sum(), k0, k1, c0, c1, n, '  '.join(o)), flush=True)
