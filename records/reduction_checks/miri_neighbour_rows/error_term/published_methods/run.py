"""Depths and errors of every method for the data and for simulated light curves. run.py VISIT white|mat|exp|sho
Targets: 0 the real transit, then full-length fake dips at KF, then (data only) short dips outside the transit.
Simulated drifts are Matern-3/2 of a given length; their size makes the white-noise fake-dip pull match the data, blue and red apart."""
import sys, time
from lib import *
v, mode = sys.argv[1:3]; T0 = time.time(); V = Visit(v); OUT = '/scratch/imalsky/miri_method/compare/out/'
NS = 15; LENGTHS = {'2min': 2/60, '5min': 5/60, '15min': .25, '30min': .5, '1h': 1., '2h': 2., '4h': 4.}
sw = V.sw; Yd = V.Y / sw; n = V.n; X, nt, _, _ = V.design(xy=True); nx = 4; nf = 1 + len(V.pos)

# observed fake-dip pull of the white fit, then the drift size that reproduces it
B0 = V.bases(nt, 2, range(nf)); X2 = V.design()[0]
d, e, q = white(X2, Yd, B0, nt, 2, V.ramp); D1, E1 = d[1:] * sw, e[1:] * sw; w = 1 / E1 ** 2
z2 = lambda g: (((D1 - (w * D1).sum(1, keepdims=True) / w.sum(1, keepdims=True)) / E1) ** 2)[:, g].mean() * 20 / 19
OBS = {'blue': z2(BLUE), 'red': z2(RED)}; TARGET = {k: max(x, 1.3 ** 2) for k, x in OBS.items()}
k30 = len(RATES) // 2; H = [np.linalg.pinv(X2[:, b + ([nt + 2 + k30] if V.ramp else [])])[0] for b in B0[1:]]
lag = abs(V.t[:, None] - V.t[None]); amp = {}
for s, r in LENGTHS.items():
    K = np.sqrt(3) * lag / r; K = (1 + K) * np.exp(-K); g = np.mean([h @ K @ h / (h @ h) for h in H]); amp[s] = {k: np.sqrt(max(x - 1, 0) / g) for k, x in TARGET.items()}
del lag, K
rng = np.random.default_rng(5); SIM = {'white': rng.standard_normal((n, 20 * NS))}
tile = lambda s: np.tile(np.where(BLUE, amp[s]['blue'], amp[s]['red']), NS)
def drift(r, m): return celerite2.GaussianProcess(terms.Matern32Term(sigma=1., rho=r), t=V.t, yerr=1e-4).dot_tril(rng.standard_normal((n, m)))
for s, r in LENGTHS.items(): SIM[s] = rng.standard_normal((n, 20 * NS)) + tile(s) * drift(r, 20 * NS)
SIM['1h common'] = rng.standard_normal((n, 20 * NS)) + tile('1h') * np.repeat(drift(1., NS), 20, 1)
names = list(SIM); Y = np.concatenate([Yd] + [SIM[s] for s in names], 1); del SIM; nc = Y.shape[1]; SW = np.tile(sw, nc // 20)
data, sims = slice(0, 20), slice(20, nc); res = {}
def save(nm, d, e): res[nm + ' d'], res[nm + ' e'] = d * SW[:d.shape[1]] * 1e6, e * SW[:d.shape[1]] * 1e6


def white_all():
    """Every method built on a white-noise fit."""
    dtm = V.dt * 60; ti = INGRESS_MIN[v]; tg = range(nt)
    # the plain fit, and its error factors from the residuals of the same fit
    B = V.bases(nt, 2, tg); d, e, q = white(X2, Y, B, nt, 2, V.ramp); save('white', d, e); b1, b2, pb, bw = [np.empty_like(d) for _ in range(4)]
    for j in tg:
        R, W = residual(X2, Y, B[j], q[j], nt, 2, V.ramp)
        b1[j] = np.maximum(np.mean(np.maximum(beta_raw(R, dtm, np.linspace(5, 20, 12)), 0), 0), 1); b2[j] = np.maximum(np.median(beta_raw(R, dtm, np.linspace(ti - 5, ti + 5, 9)), 0), 1)
        bw[j] = np.maximum(beta_raw(R, dtm, [ti])[0], 1)
        c = np.fft.irfft(np.fft.rfft(R, axis=0) * np.conj(np.fft.rfft(W, axis=0)), n, axis=0); pb[j] = e[j] * c.std(0) / np.sqrt((W ** 2).sum(0) * (R ** 2).sum(0) / (n - len(B[j])))
        if j == 0: res['beta curve'] = beta_raw(R, dtm, (1, 2, 5, 10, 15, 20, 30, 40)); R0 = R; q0 = q[0]
    save('beta 5-20 min', d, e * b1); save('beta ingress+-5', d, e * b2); save('beta ingress', d, e * bw); save('residual permutation', d, pb); print('beta', f'{time.time()-T0:.0f} s', flush=True)
    # other baselines
    for nm, kw, nn in (('white +xy', dict(xy=True), 4), ('white +quad', dict(quad=True), 3)):
        Xa = V.design(**kw)[0]; d_, e_, q_ = white(Xa, Y, V.bases(nt, nn, tg), nt, nn, V.ramp); save(nm, d_, e_)
        if nm == 'white +xy':
            bx = np.stack([np.maximum(np.median(beta_raw(residual(Xa, Y, b, q_[j], nt, nn, V.ramp)[0], dtm, np.linspace(ti - 5, ti + 5, 9)), 0), 1) for j, b in enumerate(V.bases(nt, nn, tg))]); save('beta ingress+-5 +xy', d_, e_ * bx)
    for m in (1, 5, 10):
        Xb, _, _, Yb = V.design(bin_min=m, Y=Y); d_, e_, _ = white(Xb, Yb, V.bases(nt, 2, tg), nt, 2, V.ramp); save(f'time bins {m} min', d_, e_)
    # common mode: photon-weighted white light curve of each set of 20
    f = V.fl / V.fl.sum(); U = (Y * SW).reshape(n, -1, 20); Wl = U @ f; ns = Wl.shape[1]
    dw, ew, qw = white(X2, Wl, B, nt, 2, V.ramp); cd, ce, sd, se, td, te = [np.empty_like(d) for _ in range(6)]
    for j in tg:
        r = residual(X2, Wl, B[j], qw[j], nt, 2, V.ramp)[0]; Yc = (U - r[:, :, None]).reshape(n, -1) / SW
        a = white(X2, Yc, B[j:j + 1], nt, 2, V.ramp); cd[j], ce[j] = a[0][0], a[1][0]
        # the white fit's trend held, a line refitted (WASP-39b, Tiberius)
        for i in range(ns):
            A = X2[:, B[j] + ([nt + 2 + qw[j, i]] if V.ramp else [])]; c = np.linalg.pinv(A) @ Wl[:, i]; k = 1 + (j > 0); Yt = U[:, i] / sw - (A[:, k:] @ c[k:])[:, None] / sw
            a = white(X2, Yt, B[j:j + 1], nt, 2, False); td[j, i * 20:i * 20 + 20], te[j, i * 20:i * 20 + 20] = a[0][0], a[1][0]
    save('common mode', cd, ce); save('white trend held', td, te); print('common', f'{time.time()-T0:.0f} s', flush=True)
    res['white light d'], res['white light e'] = dw * 1e6, ew * 1e6
    k2(R0)


def k2(R0):
    """K2-18b (arXiv 2504.12267 A.7): one exponential length per visit, variance ratio rho a cubic in wavelength from four nodes, fitted to the
    residuals after the first hour; medians then held in the refit, white noise fixed at the residual scatter."""
    ok = V.t > 1.; r = R0[ok] / R0[ok].std(0); LL = np.empty((len(LEN), len(AMP), nc))
    for i, l in enumerate(LEN):
        for j, a in enumerate(AMP):
            g = celerite2.GaussianProcess(terms.RealTerm(a=a * a, c=1 / l), t=V.t[ok], yerr=1.); LL[i, j] = -.5 * np.concatenate([(r[:, m:m + 600] * g.apply_inverse(r[:, m:m + 600])).sum(0) for m in range(0, nc, 600)]) - .5 * np.log(g._d).sum()
    ns = nc // 20; LL = LL.reshape(len(LEN), len(AMP), ns, 20); xn = np.linspace(WAVE[0], WAVE[-1], 4)
    LAG = np.stack([np.prod([(WAVE - xn[m]) / (xn[k] - xn[m]) for m in range(4) if m != k], 0) for k in range(4)], 1); la, ll = np.log(AMP), np.log(LEN); S, C = np.arange(ns)[:, None], np.arange(20)[None]
    def lnp(p):
        rho = np.maximum(p[:, 1:] @ LAG.T, AMP[0] ** 2); y = np.clip((.5 * np.log(rho) - la[0]) / (la[1] - la[0]), 0, len(la) - 1.001); x = np.clip((p[:, 0] - ll[0]) / (ll[1] - ll[0]), 0, len(ll) - 1.001)[:, None]
        i, j = x.astype(int), y.astype(int); fx, fy = x - i, y - j; L = (1-fx)*(1-fy)*LL[i, j, S, C] + fx*(1-fy)*LL[i+1, j, S, C] + (1-fx)*fy*LL[i, j+1, S, C] + fx*fy*LL[i+1, j+1, S, C]
        return np.where((p[:, 0] > ll[0]) & (p[:, 0] < np.log(24)) & (p[:, 1:] >= 0).all(1) & (p[:, 1:] < 1).all(1), L.sum(1), -np.inf)
    best = np.full(ns, -np.inf); p = np.zeros((ns, 5))
    for l in ll[:-4]:
        for a in (.0003, .001, .003, .01, .03, .1):
            for sl in (1., .2): c = np.tile(np.r_[l, a * np.linspace(1, sl, 4)], (ns, 1)); L = lnp(c); up = L > best; p[up] = c[up]; best[up] = L[up]
    L = best; keep = []
    for it in range(12000):
        c = p + rng.standard_normal((ns, 5)) * rng.choice([.1, .5, 1.5], (ns, 1)) * np.concatenate([np.full((ns, 1), .5), .3 * p[:, 1:] .clip(3e-4)], 1) * (rng.random((ns, 5)) < .5)
        # the step size depends on the state: include the proposal ratio
        s0, s1 = .3 * p[:, 1:].clip(3e-4), .3 * c[:, 1:].clip(3e-4); Lc = lnp(c); same = np.isclose(c[:, 1:], p[:, 1:])
        dl = np.where(same, 0, (np.log(s0 / s1))).sum(1); acc = np.log(rng.random(ns)) < Lc - L + dl; p[acc] = c[acc]; L[acc] = Lc[acc]
        if it > 3000 and it % 10 == 0: keep.append(p.copy())
    p = np.median(keep, 0); rho = np.maximum(p[:, 1:] @ LAG.T, 0); d, e = np.empty((nt, nc)), np.empty((nt, nc)); s = np.sqrt((X2 ** 2).mean(0)); Xn = X2 / s; B = V.bases(nt, 2, range(nt)); sg = R0.std(0)
    res['k2 length h'], res['k2 rho'] = np.exp(p[:, 0]), rho
    for c in range(nc):
        g = celerite2.GaussianProcess(terms.RealTerm(a=max(rho.flat[c], 1e-10), c=np.exp(-p[c // 20, 0])), t=V.t, yerr=1.); y = Y[:, c:c + 1] / sg[c]; KX = g.apply_inverse(Xn); G = Xn.T @ KX; b = KX.T @ y
        for j in range(nt if c < 20 else nf):
            a = []
            for q in range(len(RATES) if V.ramp else 1):
                cc = B[j] + ([nt + 2 + q] if V.ramp else []); N = np.linalg.inv(G[np.ix_(cc, cc)]); w = N @ b[cc, 0]; a.append((w[0], N[0, 0], .5 * b[cc, 0] @ w + .5 * np.linalg.slogdet(N)[1] + (np.log(RATES[q]) if V.ramp else 0)))
            a = np.array(a); w = np.exp(a[:, 2] - a[:, 2].max()); w /= w.sum(); mu = w @ a[:, 0]; d[j, c] = mu * sg[c] / s[j]; e[j, c] = np.sqrt(w @ (a[:, 1] + (a[:, 0] - mu) ** 2)) * sg[c] / s[j]
    d[nf:, 20:] = e[nf:, 20:] = np.nan; save('GP K2-18b', d, e); print('k2', f'{time.time()-T0:.0f} s', flush=True)


def gp_all():
    Dt = [(data, V.bases(nt, 2, range(nt)), 2), (data, V.bases(nt, 4, range(nt)), 4), (sims, V.bases(nt, 2, range(nf)), 2), (sims, V.bases(nt, 4, range(1)), 4)]
    o = gp_scan(V, X, Y, Dt, nt, nx, mode); print('scan', f'{time.time()-T0:.0f} s', flush=True); SS = SW[20:]
    for pr in PRIORS:
        for sh in (False, True):
            for k, tag in ((0, ''), (1, ' +xy')):
                nm = f'GP {mode} {pr}' + (' shared' if sh else '') + tag; d, e, w = gp_mix(o[k], pr, sw, sh); res[nm + ' d'], res[nm + ' e'] = d * sw * 1e6, e * sw * 1e6
                if k == 0: res[nm + ' post'] = w[:, :, 0]
                d, e, _ = gp_mix(o[k + 2], pr, SS, sh); res[nm + ' sim d'], res[nm + ' sim e'] = d * SS * 1e6, e * SS * 1e6


def two_scan(t1, t2, sets):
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


{'white': white_all, 'two': two_all}.get(mode, gp_all)()
np.savez(OUT + f'{v}_{mode}.npz', names=names, NS=NS, nf=nf, nt=nt, pos=V.pos, short=V.short, sw=sw, obs=[OBS['blue'], OBS['red']], amp=[[amp[s]['blue'], amp[s]['red']] for s in LENGTHS], **res)
print(v, mode, 'observed white pull blue %.2f red %.2f' % (OBS['blue'] ** .5, OBS['red'] ** .5), 'drift over white, blue/red', {s: (round(a['blue'], 3), round(a['red'], 3)) for s, a in amp.items()}, f'{time.time()-T0:.0f} s')
