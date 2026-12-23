"""Add mode 'two' (two fixed exponential timescales) to run.py."""
p='/scratch/imalsky/miri_method/compare/code/run.py'; s=open(p).read()
new='''def two_scan(t1, t2, sets):
    """Covariance s_j^2 [delta + a_j^2 exp(-dt/t1) + h^2 exp(-dt/t2)] (t in min); a_j ln-uniform .003-1 per bin, h ln-uniform .002-.7 per visit."""
    A, H_ = np.geomspace(.003, 1, 11), np.geomspace(.002, .7, 11); s = np.sqrt((X2 ** 2).mean(0)); Xn = X2 / s; out = [[] for _ in sets]
    for h in H_:
        for a in A:
            g = celerite2.GaussianProcess(terms.RealTerm(a=a * a, c=60 / t1) + terms.RealTerm(a=h * h, c=60 / t2), t=V.t, yerr=1.); KX = g.apply_inverse(Xn); G = Xn.T @ KX; ld = np.log(g._d).sum()
            for o, (sl, bases) in zip(out, sets):
                y = Y[:, sl]; yy = np.concatenate([(y[:, i:i + 600] * g.apply_inverse(y[:, i:i + 600])).sum(0) for i in range(0, y.shape[1], 600)])
                o.append(marg(G, KX.T @ y, yy, ld, n, bases, nt, 2, V.ramp)[:3])
    res_ = []
    for o, (sl, bases) in zip(out, sets):
        j = [b[0] for b in bases]; d, var, L = [np.array([x[i] for x in o]).reshape(11, 11, len(j), -1) for i in range(3)]; d = d / s[j][:, None]; var = var / s[j][:, None] ** 2
        q = np.logaddexp.reduce(L, 1); S = q.reshape(11, len(j), -1, 20).sum(3); L = L + (np.repeat(S, 20, 2) - q)[:, None]; ev = np.logaddexp.reduce(S, 0)
        w = np.exp(L - L.max((0, 1))); w /= w.sum((0, 1)); mu = (w * d).sum((0, 1)); res_.append((mu, np.sqrt((w * (var + (d - mu) ** 2)).sum((0, 1))), w[:, :, 0], ev))
    return res_


def two_all():
    (d, e, w, ev), (ds, es, _, _) = two_scan(1., 40., [(data, V.bases(nt, 2, range(nt))), (sims, B0)]); SS = SW[20:]; nm = 'two timescales'
    res.update({nm + ' d': d * sw * 1e6, nm + ' e': e * sw * 1e6, nm + ' post': w, nm + ' sim d': ds * SS * 1e6, nm + ' sim e': es * SS * 1e6}); print('two', f'{time.time()-T0:.0f} s', flush=True)
    for t1 in (.5, 1., 2., 5.):
        for t2 in (10., 20., 40., 80., 160.):
            d, e, w, ev = two_scan(t1, t2, [(data, V.bases(nt, 2, range(nt)))])[0]; res[f'scan {t1:g} {t2:g}'] = np.array([d * sw * 1e6, e * sw * 1e6]); res[f'ev {t1:g} {t2:g}'] = ev[0, 0]


'''
s=s.replace("white_all() if mode == 'white' else gp_all()", new+"{'white': white_all, 'two': two_all}.get(mode, gp_all)()"); open(p,'w').write(s)
