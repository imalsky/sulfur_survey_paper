"""Tables of step 1 from the grid. Depth changes are from each visit's production trim and ramp choice, all under the Gaussian process."""
from prep import *
O = '/scratch/imalsky/miri_method/steps/out/'; TR = ['0', '2.4', '10', '20', '30', '45', '60', '90']
wm = lambda d, e: (d / e ** 2).sum() / (1 / e ** 2).sum()
for v in VISITS:
    Z = {c: np.load(O + f'{v}_{c}.npz') for c in TR + ['prod'] + (['120', '180', '240'] if v == 'HD209458b' else [])}; P = Z['prod']; pm = 'line' if v == 'HD209458b' else 'ramp'; d0, e0 = P[pm + ' d'][0, :20], P[pm + ' e'][0, :20]
    com = [k for k in KF if all(k in z['pos'] for z in Z.values())]
    print('=====', v, 'production: %s, trim %.0f min, median error %.0f ppm, slope error %.1f; fake positions common to all trims %s' % (pm, (P['start']) * 60, np.median(e0), slope(d0, e0)[1], com))
    print(' trim model | depth change: mean, rms after offset, slope (own slope err) | med err / production | fake score (common, all) | 13 edge sets | GP: sum dlnL ramp-line, bins BIC prefers ramp | white: sum dBIC, bins | rate post <7/d, >70/d | white light: depth, ramp ppm, rate, first three 10-min means in sigma')
    for c, z in Z.items():
        n = int(z['n']); k2 = 2 * np.log(n); dl = (z['ramp lnmax'] - z['line lnmax'])[:20]; dw = 2 * (z['ramp white lnmax'] - z['line white lnmax'])[:20] - k2
        for m in ('ramp', 'line'):
            d, e = z[m + ' d'], z[m + ' e']; nd = int(z[m + ' nd']); a = d[0, :20] + (z['D0'] - P['D0']) * 1e6 - d0; s1, s2 = slope(d[0, :20], e[0, :20]), slope(d0, e0); sel = [i for i, p in enumerate(z['pos']) if p in com]
            sc = score(d[1:nd], e[1:nd]); s0 = score(d[1:nd], e[1:nd], sel)
            t = f'{c:>5s} {m} | {wm(a, e[0, :20]):+5.0f} {a.std():4.0f} {s1[0] - s2[0]:+6.1f} ({s1[1]:.1f}) | {np.median(e[0, :20] / e0):.2f} | {s0[0]:.2f} {sc[0]:.2f} | {s0.mean():.2f} {sc.mean():.2f}'
            if m == 'ramp': rp = z['ramp ratepost'][:, :20].mean(1); R = RATES * 24; t += f' | {dl.sum():+.0f} {int((2 * dl > k2).sum())} | {dw.sum():+.0f} {int((dw > 0).sum())} | {rp[R < 7].sum():.2f} {rp[R > 70].sum():.2f}'
            else: t += ' | | |'
            w = z['wl ' + m]; print(t + ' | %.0f %+.0f %.0f | %s' % (w[3], w[2], w[1], w[4:7].round(1)))
print('\nSame data, two trims: change of depth from the 90 min trim (ramp fits), mean and rms over the scatter expected from the removed data alone, sqrt(e90^2-e^2)')
for v in VISITS:
    r = np.load(O + f'{v}_90.npz')
    for m in ('ramp', 'line'):
        q = []
        for c in TR[:-1]:
            z = np.load(O + f'{v}_{c}.npz'); a = z[m + ' d'][0, :20] - r[m + ' d'][0, :20]; ex = np.sqrt(np.maximum(r[m + ' e'][0, :20] ** 2 - z[m + ' e'][0, :20] ** 2, (0.3 * r[m + ' e'][0, :20]) ** 2)); q.append(f'{c}: {a.mean():+.0f} {rms(a / ex):.2f}')
        print(f'{v:10s} {m}', ' | '.join(q))
