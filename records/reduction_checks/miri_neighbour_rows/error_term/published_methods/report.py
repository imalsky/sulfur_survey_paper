"""Tables: every method on the data (fake dips, real transit) and on the simulations (real transit, truth known)."""
import sys
from lib import *
O = '/scratch/imalsky/miri_method/compare/out/'; Zs = {v: {} for v in VISITS}
for v in VISITS:
    for m in ('white', 'mat', 'exp', 'sho', 'two'):
        z = np.load(O + f'{v}_{m}.npz'); Zs[v].update({k: z[k] for k in z.files})
names = list(Zs[VISITS[0]]['names'])
def get(v, m):
    """data d, e (targets, 20) and simulated d, e (targets, scenario, set, 20)"""
    Z = Zs[v]; d, e = Z[m + ' d'], Z[m + ' e']
    if m + ' sim d' in Z: sd, se = Z[m + ' sim d'], Z[m + ' sim e']
    elif d.shape[1] > 20: sd, se = d[:, 20:], e[:, 20:]
    else: return d[:, :20], e[:, :20], None, None
    return d[:, :20], e[:, :20], *[a.reshape(len(a), len(names), -1, 20) for a in (sd, se)]
M = ['white', 'white +xy', 'white +quad', 'time bins 1 min', 'time bins 5 min', 'time bins 10 min', 'beta 5-20 min', 'beta ingress+-5', 'beta ingress', 'beta ingress+-5 +xy', 'residual permutation',
     'common mode', 'white trend held', 'GP K2-18b', 'two timescales'] + [f'GP {k} {p}{s}{x}' for k in ('mat', 'exp', 'sho') for p in PRIORS for s in ('', ' shared') for x in ('', ' +xy')]
if __name__ == '__main__':
    rms = lambda a: np.sqrt(np.mean(a ** 2))
    print('DATA. between-bin fake-dip scatter / error, median over positions | absolute pull rms over positions and bins | short dips .25/.5/1 h pull rms | real error / white error | real depth change rms, max (ppm)')
    for v in VISITS:
        Z = Zs[v]; nf = int(Z['nf']); d0, e0, *_ = get(v, 'white'); sh = Z['short']; print('=====', v, 'fake positions', nf - 1)
        for m in M:
            d, e, *_ = get(v, m); r = rel(d[1:nf], e[1:nf]); z = d / e; c = d[0] - d0[0]
            print(f'{m:28s} {np.median(r):5.2f} [{r.min():.2f}-{r.max():.2f}] | {rms(z[1:nf]):5.2f} | ' + ' '.join(f'{rms(z[nf:][sh == w]):.2f}' for w in (.25, .5, 1.)) + f' | {np.median(e[0]/e0[0]):.2f} ({np.median(e[0]):.0f} ppm; blue {np.median((e[0]/e0[0])[BLUE]):.2f} red {np.median((e[0]/e0[0])[RED]):.2f}) | {rms(c-c.mean()):.0f} {abs(c).max():.0f} mean {c.mean():+.0f}')
    print('\nSIMULATIONS at the real transit. pull rms (1 = honest) by drift length; in brackets the share of |pull|<1 (0.68 = honest)')
    for v in VISITS:
        print('=====', v); print(' ' * 28, ' '.join(f'{x:>12s}' for x in names), ' bias/err')
        for m in M:
            _, _, sd, se = get(v, m)
            if sd is None: continue
            z = sd[0] / se[0]; print(f'{m:28s} ' + ' '.join(f'{rms(z[k]):5.2f} ({(abs(z[k]) < 1).mean():.2f})' for k in range(len(names))) + f'  {np.nanmean(z):+.3f}')
