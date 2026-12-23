"""Extraction arms of HAT-P-12b, all under the common rule (30 min, line, ramp, published process); changes from half-width 5, background pixels only."""
from prep import *
import xarray as xr
R = '/scratch/imalsky/miri_method/steps/ap/'; v = 'HAT-P-12b'
def first(a): return glob.glob(R + a + '/data/inhouse_reductions/*/mirimage/Stage3/*/*/*SpecData.h5')[0]
def run(a): o = prep(v, .5, s3=first(a)); return o, fit(o, True)
p0 = xr.open_dataset(glob.glob(rl.P + f'data/inhouse_reductions/{v}_MIRI_LRS/mirimage/Stage3/*/*/*SpecData.h5')[0]); p1 = xr.open_dataset(first('std5')); ok = np.logical_not(np.logical_or(p0.optmask.values, p1.optmask.values)); q = (p1.optspec.values / p0.optspec.values - 1)[ok]
print('rerun against production Stage 3: largest relative difference of a flux %.1e, masks differ at %d points' % (np.nanmax(abs(q)), (p0.optmask.values != p1.optmask.values).sum()))
B = {a: run(a) for a in ('std5', 'bg3', 'bg4', 'full5', 'full4', 'run5', 'run4', 'bg5i', 'bg4i', 'full5i', 'run5i')}
o0, r0 = B['std5']; d0, e0 = r0.d[0, :20], r0.e[0, :20]; print('median error %.0f ppm, slope error %.0f' % (np.median(e0), slope(d0, e0)[1]))
print('arm | depth change: mean, rms after offset, max, slope (own slope err) | rms change / error | error ratio | white noise ratio blue, red | 5 sigma points replaced | fake score, 13 edge sets')
for a, (o, r) in B.items():
    if a.endswith('i'): continue
    c = r.d[0, :20] - d0; s = score(r.d[1:r.nd], r.e[1:r.nd]); q = o.sw / o0.sw; print(f'{a:6s} | {c.mean():+4.0f} {c.std():3.0f} {abs(c).max():3.0f} {slope(r.d[0, :20], r.e[0, :20])[0] - slope(d0, e0)[0]:+5.1f} ({slope(r.d[0, :20], r.e[0, :20])[1]:.0f}) | {rms(c / e0):.2f} | {np.median(r.e[0, :20] / e0):.3f} | {q[:10].mean():.3f} {q[10:20].mean():.3f} | {o.nbad:.5f} | {s[0]:.2f}, {s.mean():.2f}')
for a, b in (('bg5', 'std5'), ('bg4', 'bg4'), ('full5', 'full5'), ('run5', 'run5')): c = B[a + 'i'][1].d[0, :20] - B[b][1].d[0, :20]; print('200 ppm added in the images, %s: %.1f, scatter over bins %.1f' % (a, c.mean(), c.std()))
t = o0.L['t']; q = rl.shape(o0.L, 6.9, t, o0.D0)[0]; i = q > .5 * q.max(); early = (t - t[0]) * 24 < .5
for a in ('full5', 'run5'): m = np.load(R + a + '/newmask.npy')[0]; print(a, 'pixels masked in the aperture per integration: in transit %.3f, out %.3f, first 30 min %.3f' % (m[i].mean(), m[np.logical_not(np.logical_or(i, early))].mean(), m[early].mean()))
print('Would a fixed 5 sigma cut over the whole visit clip the transit elsewhere? depth in units of the noise of the brightest pixel (approx.: row noise over sqrt(0.35)), largest over rows 5-10 um')
for u in VISITS:
    L = rl.load(u); f = np.where(L['optmask'], np.nan, L['opt'])[L['keep']]; w = (L['wave'] > 5) & (L['wave'] < 10); n = 1.4826 * np.nanmedian(abs(np.diff(f[:, w], axis=0)), 0) / 2 ** .5 / np.nanmedian(f[:, w], 0); print('  %-10s %.1f sigma' % (u, np.median(L['prod'][:, 0]) * 1e-6 / (n.min() / .35 ** .5)))
