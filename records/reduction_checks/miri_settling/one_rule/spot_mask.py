"""WASP-80b MIRI: depth per 0.25 um bin and in white light with the spot windows masked and unmasked, Matern-3/2 process, first 30 min cut."""
import sys, glob, os
sys.path[:0] = ['/scratch/imalsky/miri_method/compare/code', '/scratch/imalsky/miri_err_review']
import numpy as np, re, celerite2
import rl, lib
L = rl.load('WASP-80b'); t = L['t']; d = L['d']; ED = np.arange(5, 10.01, .25); D0 = np.median(L['prod'][:, 0]) * 1e-6
late = t - t[0] >= 1800 / 86400; prod = L['keep']; first = np.argmax(prod); spot = np.logical_not(prod) & (np.arange(len(t)) > first)
print('masked after the start cut:', int(spot.sum()), 'integrations')
f0 = np.where(L['optmask'], np.nan, L['opt']).astype(float); w = L['wave']; med = np.nanmedian(f0, 0)
idx = [np.flatnonzero((w >= a) & (w < a + .25) & (L['x'] != 352)) for a in ED[:-1]]
fl = np.where(np.isfinite(f0), f0, med)
Yall = np.stack([fl[:, i].sum(1) for i in idx] + [fl[:, np.concatenate(idx)].sum(1)], 1)
out = {}
for nm, k in (('masked', late & np.logical_not(spot)), ('unmasked', late)):
    tt = (t[k] - t[k][0]) * 24; Y = Yall[k]; Y = np.log(Y / np.median(Y, 0)); wv = list(ED[:-1] + .125) + [7.0]
    Y = Y - np.stack([rl.shape(L, x, t[k], D0)[1] for x in wv], 1); r = Y - np.apply_along_axis(lambda y: np.convolve(np.pad(y, 10, mode='edge'), np.ones(21) / 21, 'valid'), 0, Y); Y = np.where(abs(r) > 5 * r.std(0), Y - r, Y)
    q = rl.shape(L, 6.9, t[k], D0)[0]; sw = 1.4826 * np.median(abs(np.diff(Y, axis=0)), 0) / 2 ** .5
    X = np.stack([q, np.ones_like(tt), (tt - tt.mean()) / np.ptp(tt)] + [np.exp(-r1 * tt) for r1 in lib.RATES], 1)
    class V: pass
    V.t, V.ramp = tt, True
    for lab, kern in (('GP', 1),):
        o = lib.gp_scan(V, X, Y / sw, [(slice(0, 21), [[0, 1, 2]], 2)], 1, 2, 'mat')[0]; dg, eg, _ = lib.gp_mix(o, 'W80', sw)
    out[nm] = (D0 * 1e6 - dg[0] * sw * 1e6, eg[0] * sw * 1e6)
a, b = out['unmasked'], out['masked']; dd = a[0] - b[0]; b1 = np.polyfit(ED[:-1] + .125, dd[:20], 1)
print('white light: masked %.0f +- %.0f, unmasked %.0f +- %.0f, change %+.0f ppm' % (b[0][20], b[1][20], a[0][20], a[1][20], dd[20]))
print('bins: mean %+.0f rms about it %.0f slope %+.1f ppm/um, median error %.0f masked, %.0f unmasked' % (dd[:20].mean(), dd[:20].std(), b1[0], np.median(b[1][:20]), np.median(a[1][:20])))
print(' '.join('%+.0f' % x for x in dd[:20]))
