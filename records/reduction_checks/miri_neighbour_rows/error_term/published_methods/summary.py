"""One line per method: per visit fake-dip score / error growth / pull and 1 sigma coverage at the real transit in simulations (drifts 15 min to 4 h)."""
from report import *
rms = lambda a: np.sqrt(np.mean(a ** 2))
for v in VISITS:
    Z = Zs[v]; k = Z['k2 length h']; r = Z['k2 rho'][0]; print(v, 'K2-18b kernel on the data: length %.1f min, rho 5.1/7.4/9.9 um %.4f %.4f %.4f' % (k[0] * 60, r[0], r[9], r[19]))
    w = Z['GP mat W80 post']; g = lambda a, ax: [a[np.searchsorted(np.cumsum(w[..., i].sum(ax)), .5)] for i in range(20)]
    print('   Matern-3/2 per bin: median length, min', np.round(np.array(g(LEN, 1)) * 60, 1), 'share of posterior above 1 h', w[LEN > 1].sum((0, 1)).round(2))
for m in M:
    if '+xy' in m and m != 'white +xy' and m != 'GP mat W80 +xy': continue
    row = []; miss = []; P1 = []; P0 = []; C = []
    for v in VISITS:
        nf = int(Zs[v]['nf']); d, e, sd, se = get(v, m); e0 = get(v, 'white')[1]; s = np.median(rel(d[1:nf], e[1:nf])); z = sd[0] / se[0]; row.append(f'{s:.2f} x{np.median(e[0]/e0[0]):.2f} {rms(z[3:8]):.2f}/{(abs(z[3:8])<1).mean():.2f}'); miss.append(np.log(s)); P1.append(rms(z[3:8])); P0.append(rms(z[0])); C.append((abs(z[3:8]) < 1).mean())
    print(f'{m:24s}', ' | '.join(row), f'| worst score {np.exp(max(miss)):.2f} | sims long {np.mean(P1):.2f} cover {np.mean(C):.2f} white {np.mean(P0):.2f}')
