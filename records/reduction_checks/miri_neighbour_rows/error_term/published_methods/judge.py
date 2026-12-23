"""How well the fake-dip score can tell methods apart, which drift lengths the data allow, and whether the two timescales are tuned."""
from report import *
rms = lambda a: np.sqrt(np.mean(a ** 2)); med = lambda d, e, nf: np.median(rel(d[1:nf], e[1:nf]), 0)
SEL = ['white', 'time bins 10 min', 'beta 5-20 min', 'beta ingress+-5', 'GP K2-18b', 'GP mat W80', 'GP mat W80 shared', 'GP exp W80', 'GP mat HD106315', 'GP mat HD106315 shared', 'GP exp HD106315', 'two timescales']
print('Fake-dip score of the data, its mean +- scatter over 15 simulated visits by drift length, and the number of 15 that reach the data')
for v in VISITS:
    nf = int(Zs[v]['nf']); print('=====', v)
    for m in SEL:
        d, e, sd, se = get(v, m); x = med(d, e, nf); s = med(sd, se, nf)
        print(f'{m:24s} data {x:.2f} | ' + ' '.join(f'{n} {s[k].mean():.2f}+-{s[k].std():.2f} [{int((s[k] >= x).sum())}]' for k, n in enumerate(names)) + f' | data |pull|<1 {np.mean(abs(d[1:nf]/e[1:nf]) < 1):.2f}')
print('\nPaired difference in score from the published Matern-3/2 per bin: data, then mean +- scatter in simulations (all lengths 15 min and up, and short ones)')
for v in VISITS:
    nf = int(Zs[v]['nf']); a = get(v, 'GP mat W80'); x0, s0 = med(a[0], a[1], nf), med(a[2], a[3], nf); t0 = a[2][0] / a[3][0]
    for m in ('GP K2-18b', 'two timescales', 'GP mat HD106315 shared', 'GP mat W80 shared', 'GP exp W80'):
        d, e, sd, se = get(v, m); x = med(d, e, nf) - x0; s = med(sd, se, nf) - s0
        print(f'{v:10s} {m:24s} data {x:+.2f} | long {s[3:8].mean():+.2f}+-{s[3:8].std():.2f} short {s[1:3].mean():+.2f}+-{s[1:3].std():.2f} | median error ratio to it at the real transit {np.median(e[0]/a[1][0]):.2f} | depth difference rms {rms(d[0]-a[0][0]):.0f} ppm')
print('\nDrift lengths allowed by the data: beta (blue, red medians) at 2, 10, 20 min and white pull of short dips .25/.5/1 h, data against simulations')
for v in VISITS:
    Z = Zs[v]; nf = int(Z['nf']); b = Z['beta curve']; sh = Z['short']; z = Z['white d'][nf:] / Z['white e'][nf:]; ns = int(Z['NS'])
    show = lambda bb, zz: 'beta ' + ' '.join(f'{np.median(bb[i][:, g]):.2f}' for i in (1, 3, 5) for g in (BLUE, RED)) + ' | short ' + ' '.join(f'{rms(zz[sh == w]):.2f}' for w in (.25, .5, 1.))
    print('=====', v, '(beta: 2 min blue, red; 10 min blue, red; 20 min blue, red)'); print(f'{"data":10s}', show(b[:, None, :20], z[:, :20])); T = ('beta', 'short')
    for k, n in enumerate(names):
        c = slice(20 + k * ns * 20, 20 + (k + 1) * ns * 20); bb, zz = b[:, c].reshape(8, ns, 20), z[:, c]
        one = np.array([[np.median(bb[i, s][g]) for i in (1, 3, 5) for g in (BLUE, RED)] for s in range(ns)]); dv = np.array([np.median(b[i, :20][g]) for i in (1, 3, 5) for g in (BLUE, RED)])
        print(f'{n:10s}', show(bb, zz), '| data in simulation scatters', ((dv - one.mean(0)) / one.std(0)).round(1))
print('\nTwo timescales: score of the data by (short, long) in minutes; ln evidence relative to (1, 40)')
T1, T2 = (.5, 1., 2., 5.), (10., 20., 40., 80., 160.); G = {}
for v in VISITS:
    Z = Zs[v]; nf = int(Z['nf']); G[v] = np.array([[med(*Z[f'scan {a:g} {b:g}'], nf) for b in T2] for a in T1]); E = np.array([[float(Z[f'ev {a:g} {b:g}']) for b in T2] for a in T1])
    print(v); [print(f'  {a:>4g} ', G[v][i].round(2), (E[i] - E[1, 2]).round(1)) for i, a in enumerate(T1)]
miss = lambda vs: sum((np.log(G[v] / .94)) ** 2 for v in vs); a = np.unravel_index(np.argmin(miss(VISITS)), (4, 5)); print('best for all five', T1[a[0]], T2[a[1]], 'rms ln miss', np.sqrt(miss(VISITS) / 5).round(3).tolist())
for v in VISITS:
    a = np.unravel_index(np.argmin(miss([u for u in VISITS if u != v])), (4, 5)); print(f'  chosen without {v}: {T1[a[0]]:g}, {T2[a[1]]:g} min; score on it {G[v][a]:.2f}, own best {G[v].flat[np.argmin(abs(np.log(G[v]/.94)))]:.2f}, (1,40) {G[v][1, 2]:.2f}')
