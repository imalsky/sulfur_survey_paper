"""Check on real injections: a batman-shaped dip of known depth is multiplied into the measured flux at each fake position, fitted with the
transit shape at 1.0 and at the injected depth, and compared with the fit without it. The fit is linear, so the recovered depth less the
no-injection depth should be the injected one. inject.py VISIT"""
import sys
from lib import *
v = sys.argv[1]; V = Visit(v); X, nt, nn, _ = V.design(); nf = 1 + len(V.pos); B = V.bases(nt, nn, range(1, nf)); sw = V.sw
def gp_fit(Y):
    """Matern-3/2, ln variance U(-22,-8), ln length/day U(-8,0), one kernel per bin."""
    o = gp_scan(V, X, Y / sw, [(slice(0, 20), B, nn)], nt, nn, 'mat')[0]; d, e, _ = gp_mix(o, 'W80', sw); return d * sw * 1e6, e * sw * 1e6
d0, e0 = gp_fit(V.Y); w0 = white(X, V.Y / sw, B, nt, nn, V.ramp)
for D in (500e-6, 2000e-6):
    dg, dw = np.empty((nf - 1, 20)), np.empty((nf - 1, 20))
    for j in range(nf - 1):
        Yi = V.Y - np.log1p(-D * V.Q[:, j])[:, None]     # amplitudes are positive for a deeper dip in the sign used by the fit
        Bj = [B[j]]; o = gp_scan(V, X, Yi / sw, [(slice(0, 20), Bj, nn)], nt, nn, 'mat')[0]; dg[j] = gp_mix(o, 'W80', sw)[0][0] * sw * 1e6
        dw[j] = white(X, Yi / sw, Bj, nt, nn, V.ramp)[0][0] * sw * 1e6
    r = lambda d, b, e: f'recovered less injected: mean {np.mean(d - b) - D*1e6:+.1f} ppm, scatter {np.std(d - b):.2f} ppm ({np.mean(d - b)/D/1e6*100:.2f} %) | against truth: mean {np.mean(d) - D*1e6:+.0f} ppm = {np.mean((d - D*1e6)/e):+.2f} error, |pull|<1 {np.mean(abs(d - D*1e6 - (np.mean(d-b)-D*1e6)) < e):.2f}'
    print(v, f'{D*1e6:.0f} ppm GP   ', r(dg, d0, e0), flush=True); print(v, f'{D*1e6:.0f} ppm white', r(dw, w0[0] * sw * 1e6, w0[1] * sw * 1e6), flush=True)
