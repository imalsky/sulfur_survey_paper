"""Checks of the common rule (30 min, line, ramp). (1) four full visits cut off like HD 209458b against their own full fits; (2) HD 209458b against NIRCam;
(3) trace position and width. All depths ppm."""
from prep import *
O = '/scratch/imalsky/miri_method/steps/out/'; I = rl.P + 'data/inhouse_reductions/'
print('(1) visit cut off 0.27 of the duration after first contact, less the full visit at 30 min with the ramp: mean, rms after offset, slope change (err) | rms of change over sqrt(e_part^2-e_full^2) | median error part/full')
for m in ('ramp', 'line'):
    for c in ('2.4', '10', '20', '30', '45', '60', '90'):
        t = []; A = []
        for v in ('WASP-107b', 'WASP-80b', 'WASP-39b', 'HAT-P-12b'):
            f, p = np.load(O + f'{v}_30.npz'), np.load(O + f'{v}_{c}_part.npz'); a = p[m + ' d'][0, :20] - f['ramp d'][0, :20]; e, e0 = p[m + ' e'][0, :20], f['ramp e'][0, :20]; ex = np.sqrt(np.maximum(e ** 2 - e0 ** 2, (.3 * e0) ** 2)); s = slope(a, ex); A.append(rms(a / ex))
            t.append(f'{v} {a.mean():+4.0f} {a.std():3.0f} {s[0]:+5.0f}({s[1]:.0f}) | {A[-1]:.2f} | {np.median(e / e0):.1f}')
        print(f'{m} {c:>4s}: ' + ' || '.join(t) + f' || all {rms(A):.2f}')
print('\n(2) MIRI 5.0-5.5 um less NIRCam F444W 4.7-5.0 um (ppm), by rule')
for v in ('HD209458b', 'WASP-107b', 'WASP-80b'):
    P = pd.read_csv(I + f'{v}_F444W/spectrum/F444W_NRCALONG_R100.csv'); P = P[P.wave > 4.7]; n = (P['rp/rs'] ** 2 * 1e6).values; ne = (P['rp/rs'] * (P['rp/rs_err_low'] + P['rp/rs_err_hih']) * 1e6).values; r = []
    for c, m in (('30', 'ramp'), ('30', 'line'), ('60', 'ramp'), ('60', 'line'), ('prod', 'line'), ('prod', 'ramp')):
        z = np.load(O + f'{v}_{c}.npz'); d, e = z[m + ' d'][0, :2] + z['D0'] * 1e6, z[m + ' e'][0, :2]; w = 1 / e ** 2; r.append(f'{c} {m} {(w * d).sum() / w.sum() - (n / ne ** 2).sum() / (1 / ne ** 2).sum():+.0f}+-{w.sum() ** -.5:.0f}')
    print(v, 'NIRCam %.0f+-%.0f' % ((n / ne ** 2).sum() / (1 / ne ** 2).sum(), (1 / ne ** 2).sum() ** -.5), ' '.join(r))
print('\n(3) position and width added, same visit, trim and ramp. depth change mean, rms, max, slope | rms change / error | median error ratio | fake score, 13 edge sets: without, with | GP: sum 2dlnL (40 terms expected 40), bins with BIC>0, with 2dlnL>6 | white: same | |coef|/err rms position, width | rms of change predicted by the coefficients alone')
for v in VISITS:
    for c in ('prod', '30', '60'):
        z = np.load(O + f'{v}_{c}.npz'); m = 'line' if v == 'HD209458b' and c == 'prod' else 'ramp'; x = m + '_xy'; nd = int(z[m + ' nd']); d, e, dx, ex = z[m + ' d'], z[m + ' e'], z[x + ' d'], z[x + ' e']; a = (dx[0] - d[0])[:20]; k = 2 * np.log(int(z['n']))
        g = 2 * (z[x + ' lnmax'] - z[m + ' lnmax'])[:20]; w = 2 * (z[x + ' white lnmax'] - z[m + ' white lnmax'])[:20]; s0, s1 = score(d[1:nd], e[1:nd]), score(dx[1:nd], ex[1:nd]); sl, sl0 = slope(dx[0, :20], ex[0, :20]), slope(d[0, :20], e[0, :20]); q = dx[nd:, :20] / ex[nd:, :20]
        print(f'{v:10s} {c:>4s} {m} | {a.mean():+4.0f} {a.std():3.0f} {abs(a).max():3.0f} {sl[0] - sl0[0]:+5.1f} ({sl[1]:.0f}) | {rms(a / e[0, :20]):.2f} | {np.median(ex[0, :20] / e[0, :20]):.3f} | {s0[0]:.2f} {s1[0]:.2f}, {s0.mean():.2f} {s1.mean():.2f} | {g.sum():.0f} {(g > k).sum()} {(g > 6).sum()} | {w.sum():.0f} {(w > k).sum()} {(w > 6).sum()} | {rms(q[0]):.1f} {rms(q[1]):.1f}')
