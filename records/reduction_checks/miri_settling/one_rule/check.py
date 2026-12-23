"""Reproduce the logged numbers: (1) the old code run as it is, against its saved output; (2) the new code at the production trim against the same. check.py VISIT"""
import sys, time
from prep import *
import lib
v = sys.argv[1]; T0 = time.time(); Z = np.load(f'/scratch/imalsky/miri_method/compare/out/{v}_mat.npz'); nf = int(Z['nf']); d1, e1 = Z['GP mat W80 d'][:nf], Z['GP mat W80 e'][:nf]
W = lib.Visit(v); X, nt, nn, _ = W.design(); o = lib.gp_scan(W, X, W.Y / W.sw, [(slice(0, 20), W.bases(nt, nn, range(nf)), nn)], nt, nn, 'mat')[0]; d, e, _ = lib.gp_mix(o, 'W80', W.sw); d, e = d * W.sw * 1e6, e * W.sw * 1e6
print(v, 'old code: largest difference from its saved output, ppm %.3f' % abs(np.concatenate([d - d1, e - e1])).max(), 'score %.2f saved %.2f' % (score(d[1:], e[1:])[0], score(d1[1:], e1[1:])[0]), flush=True)
V_ = prep(v); print('light curves: n', V_.n, W.n, 'largest difference ppm %.3f' % (1e6 * abs(V_.Y[:, :20] - W.Y).max()), 'positions', V_.pos, W.pos, 'pre-transit h %.2f' % V_.pre_h)
r = fit(V_, W.ramp); a, b = r.d[:nf, :20], r.e[:nf, :20]
print('new code: real transit depth %.3f, error %.3f; fake dips %.3f ppm largest difference' % (abs(-d1[0] - a[0]).max(), abs(e1[0] - b[0]).max(), abs(-d1[1:] - a[1:]).max()), 'score %.2f' % score(a[1:], b[1:])[0])
q = score(r.d[1:nf], r.e[1:nf]); print('13 sets of bin edges: mean %.2f range %.2f-%.2f' % (q.mean(), q.min(), q.max()), f'{time.time() - T0:.0f} s')
P = pd.read_csv(rl.P + f'data/inhouse_reductions/{v}_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100.csv'); p = P[(P.wave > 5) & (P.wave < 10)]; wh = fit(V_, W.ramp, white=True); c = V_.D0 * 1e6 + wh.d[0, :20] - (p['rp/rs'] ** 2 * 1e6).values if len(p) == 20 else np.zeros(1)
print('white fit less production spectrum: mean %.0f rms %.0f ppm (%d bins)' % (c.mean(), c.std(), len(p)))
