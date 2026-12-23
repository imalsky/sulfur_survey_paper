"""One visit and one start trim: the published Gaussian process with and without the exponential ramp, on 13 sets of bin edges, with and without trace terms.
grid.py VISIT TRIM_MIN|prod [part]     part: the visit cut off 0.27 of the transit duration after first contact, as HD 209458b is."""
import sys, time
from prep import *
v, c = sys.argv[1:3]; part = 'part' in sys.argv[3:]; T0 = time.time(); cut = None if c == 'prod' else float(c) / 60; end = 0.
if part:
    o = prep(v, cut, shifts=[]); end = o.L['t'][-1] * 24 - (o.L['t'][0] * 24 + o.t[o.inside][0] + .27 * o.dur * 24)
o = prep(v, cut, shifts=[] if part else range(-6, 7), end_h=max(end, 0)); res = dict(pos=o.pos, D0=o.D0, pre_h=o.pre_h, n=o.n, sw=o.sw, span=o.span, start=o.t[0])
if part: o.pos = o.pos[:0]; o.Q = o.Q[:, :0]
for nm, ramp, xy in (('ramp', True, False), ('line', False, False), ('ramp_xy', True, True), ('line_xy', False, True)):
    if part and xy: continue
    if xy and c not in ('prod', '30', '60'): continue
    r = fit(o, ramp, xy); res.update({nm + ' ' + k: getattr(r, k) for k in ('d', 'e', 'lnev', 'lnmax', 'best')}); res[nm + ' nd'] = r.nd
    if ramp: res[nm + ' ratepost'] = r.ratepost
    w = fit(o, ramp, xy, Y=o.Y[:, :20], white=True); res.update({nm + ' white ' + k: getattr(w, k) for k in ('d', 'e', 'lnmax', 'best')})
if not part:      # white light: 10-minute means of the residuals of a white-noise fit, first hour against the rest
    f = o.fl / o.fl.sum(); y = o.Y[:, :20] @ f; x = (o.t - o.t.mean()) / o.span; bn = ((o.t - o.t[0]) * 6).astype(int)
    for nm, ramp in (('ramp', True), ('line', False)):
        B = None
        for q in (np.geomspace(5, 100, 25) / 24 if ramp else [0]):
            A = np.stack([o.q0, np.ones(o.n), x] + ([np.exp(-q * (o.t - o.t[0]))] if ramp else []), 1); p = np.linalg.lstsq(A, y, rcond=None)[0]; R = y - A @ p; s = (R ** 2).sum()
            if B is None or s < B[0]: B = (s, R, q * 24, p[-1] * 1e6, o.D0 * 1e6 - p[0] * 1e6)
        m = np.array([B[1][bn == i].mean() for i in range(bn.max() + 1) if (bn == i).sum() > 3]) * 1e6; res['wl ' + nm] = np.r_[B[0], B[2], B[3], B[4], m[:6] / m[6:].std()]; res['wl n'] = o.n
np.savez(f'/scratch/imalsky/miri_method/steps/out/{v}_{c}{"_part" if part else ""}.npz', **res)
print(v, c, part, 'n', o.n, 'pre h %.2f' % o.pre_h, 'pos', o.pos, f'{time.time() - T0:.0f} s')
