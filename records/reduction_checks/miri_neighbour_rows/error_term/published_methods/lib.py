"""MIRI LRS transit light curves: designs, white-noise fits and Gaussian-process fits with all linear terms integrated out.
Times in hours, depths and light curves in relative flux. Columns of Y are light curves (20 bins, or 20 bins x simulations)."""
import glob
import numpy as np, celerite2, xarray as xr
from celerite2 import terms

D = '/scratch/imalsky/miri_err_review/'
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/'
VISITS = ['WASP-107b', 'WASP-80b', 'WASP-39b', 'HD209458b', 'HAT-P-12b']
INGRESS_MIN = {'WASP-107b': 21.1, 'WASP-80b': 19.8, 'WASP-39b': 26.9, 'HD209458b': 25.8, 'HAT-P-12b': 17.7}   # from orbit.json
KF = (-1.3, -1, -.7, -.4, .4, .7, 1, 1.3)            # fake dip centres in transit durations from the real one
RATES = np.geomspace(5, 100, 13) / 24                # ramp rate per hour; prior uniform in rate (5-100 per day)
LEN = np.exp(np.arange(-8, 2.01, 2/3)) * 24          # GP length, h: 29 s to 7.4 d
AMP = np.geomspace(.004, 25, 22)                     # GP amplitude over the white noise of one sample
WAVE = 5.125 + .25 * np.arange(20); BLUE = WAVE < 7.5; RED = WAVE > 7.5


class Visit:
    def __init__(self, v):
        z = np.load(D + v + '.npz'); self.v = v; self.ramp = bool(z['ramp'])
        s3 = xr.open_dataset(glob.glob(P + f'{v}_MIRI_LRS/mirimage/Stage3/*/ap*/*SpecData.h5')[0]); ts = s3.time.values.astype(float)
        i = np.searchsorted(ts, z['t']); assert np.allclose(ts[i], z['t'], atol=1e-9, rtol=0)
        xy = np.stack([s3.centroid_y.values[i], s3.centroid_sy.values[i]], 1).astype(float)
        m = np.nanmedian(xy, 0); s = 1.4826 * np.nanmedian(abs(xy - m), 0); xy = (xy - m) / s
        good = abs(xy) < 6; self.nbadxy = int(good.size - good.sum()); xy = np.where(good, xy, 0)
        t, Y, q0, Q = (z['t'] - ts[0]) * 24, z['Y'], z['q0'], z['Q']
        if v == 'HD209458b':
            k = len(t) // 4 * 4; f = lambda a: a[:k].reshape((k // 4, 4) + a.shape[1:]).mean(1); t, Y, q0, Q, xy = map(f, (t, Y, q0, Q, xy))
        self.t, self.Y, self.q0, self.xy, self.n = t, Y - Y.mean(0), q0, xy, len(t)
        self.dt = np.median(np.diff(t)); self.dur = float(z['dur']) * 24; self.fl = z['fl']; fin = z['fin']
        self.pos = [k for k in KF if np.min(abs(fin - k)) < .01]; self.Q = Q[:, [int(np.argmin(abs(fin - k))) for k in self.pos]]
        self.sw = 1.4826 * np.median(abs(np.diff(self.Y, axis=0)), 0) / 2 ** .5
        inside = q0 > .01 * q0.max(); self.short = []; S = []     # short trapezoids lying wholly outside the real transit
        for w in (.25, .5, 1.):
            for a, b in ((t[0], t[inside][0]), (t[inside][-1], t[-1])):
                for c in np.arange(a + w / 2, b - w / 2 + 1e-9, w):
                    u = np.clip((w / 2 - abs(t - c)) / (.15 * w), 0, 1)
                    if u.sum() * self.dt > .7 * .85 * w: self.short.append(w); S.append(u)
        self.S = np.stack(S, 1); self.short = np.array(self.short)
        self.oot = (len(t) - inside.sum()) * self.dt; self.span = np.ptp(t)

    def design(self, xy=False, quad=False, bin_min=None, Y=None):
        """Columns: transit, fake dips, short dips, nuisance terms, ramps. Returns X, the number of dips and nuisance terms, and Y (binned if asked)."""
        x = (self.t - self.t.mean()) / self.span; nu = [np.ones(self.n), x] + ([x * x] if quad else []) + (list(self.xy.T) if xy else [])
        R = [np.exp(-r * (self.t - self.t[0])) for r in RATES] if self.ramp else []
        X = np.concatenate([self.q0[:, None], self.Q, self.S, np.stack(nu + R, 1)], 1)
        nt = 1 + self.Q.shape[1] + self.S.shape[1]
        if bin_min:
            s = ((self.t - self.t[0]) * 60 / bin_min).astype(int); s = np.unique(s, return_inverse=True)[1]; c = np.bincount(s); ok = c > .5 * np.median(c)
            B = lambda a: np.stack([np.bincount(s, a[:, j]) for j in range(a.shape[1])], 1)[ok] / c[ok, None]
            X, Y = B(X), B(Y)
        return X, nt, len(nu), Y

    def bases(self, nt, nn, targets):
        """Design columns for each target: the target first, the real transit always free."""
        return [[j] + ([0] if j else []) + list(range(nt, nt + nn)) for j in targets]


def marg(G, b, yy, ld, n, bases, nt, nn, ramp, nx=None):
    """For each target: posterior mean, variance and ln evidence with noise scale, linear terms and ramp rate integrated out.
    nx: number of nuisance columns in G when the bases use fewer of them."""
    out = []; nr = len(RATES) if ramp else 1; first = nt + (nn if nx is None else nx)
    for base in bases:
        a = []
        for q in range(nr):
            c = base + ([first + q] if ramp else []); C = np.linalg.cholesky(G[np.ix_(c, c)]); Ci = np.linalg.inv(C); u = Ci @ b[c]; nu = n - len(c)
            rss = yy - (u * u).sum(0); a.append((Ci[:, 0] @ u, (Ci[:, 0] ** 2).sum() * rss / nu, -nu / 2 * np.log(rss) - ld / 2 - np.log(np.diag(C)).sum() + (np.log(RATES[q]) if ramp else 0)))
        d, var, L = [np.array([r[i] for r in a]) for i in range(3)]; m = L.max(0); w = np.exp(L - m); s = w.sum(0); w /= s; mu = (w * d).sum(0)
        out.append((mu, (w * (var + (d - mu) ** 2)).sum(0), m + np.log(s), np.argmax(L, 0)))
    return [np.array([o[i] for o in out]) for i in range(4)]     # each (targets, columns)


def white(X, Y, bases, nt, nn, ramp):
    s = np.sqrt((X ** 2).mean(0)); X = X / s; d, var, L, q = marg(X.T @ X, X.T @ Y, (Y ** 2).sum(0), 0., len(X), bases, nt, nn, ramp)
    j = [b[0] for b in bases]; return d / s[j][:, None], np.sqrt(var) / s[j][:, None], q


def residual(X, Y, base, q, nt, nn, ramp):
    """Residuals at each column's best ramp rate, and the weights of the target amplitude."""
    R = np.empty_like(Y); W = np.empty_like(Y)
    for k in np.unique(q):
        A = X[:, base + ([nt + nn + k] if ramp else [])]; i = q == k; p = np.linalg.pinv(A); R[:, i] = Y[:, i] - A @ (p @ Y[:, i]); W[:, i] = p[0][:, None]
    return R, W


def beta_raw(R, dt_min, sizes):
    """Binned residual scatter over the white expectation for each bin size in minutes (Pont 2006, Winn 2008): (sizes, columns)."""
    n = len(R); out = []; C = np.concatenate([np.zeros((1, R.shape[1])), np.cumsum(R, 0)])
    for m in np.maximum(np.round(np.asarray(sizes) / dt_min).astype(int), 1):
        M = n // m; b = np.diff(C[:M * m + 1:m], axis=0) / m; out.append(np.sqrt((b ** 2).mean(0)) / (R.std(0) / np.sqrt(m) * np.sqrt(M / (M - 1))))
    return np.array(out)


def kernel(kind, a, r):
    if kind == 'mat': return terms.Matern32Term(sigma=a, rho=r)
    if kind == 'exp': return terms.RealTerm(a=a * a, c=1 / r)
    return terms.SHOTerm(sigma=a, rho=2 * np.pi * r, Q=.25)


def gp_scan(V, X, Y, sets, nt, nx, kind):
    """marg() on the (length, amplitude) grid. Y in units of the white noise. sets: list of (column slice, bases, nuisance count)."""
    s = np.sqrt((X ** 2).mean(0)); X = X / s; out = [[] for _ in sets]
    for r in LEN:
        for a in AMP:
            g = celerite2.GaussianProcess(kernel(kind, a, r), t=V.t, yerr=1.); KX = g.apply_inverse(X); G = X.T @ KX; b = KX.T @ Y
            yy = np.concatenate([(Y[:, i:i + 600] * g.apply_inverse(Y[:, i:i + 600])).sum(0) for i in range(0, Y.shape[1], 600)]); ld = np.log(g._d).sum()
            for o, (sl, bases, nn) in zip(out, sets): o.append(marg(G, b[:, sl], yy[sl], ld, len(X), bases, nt, nn, V.ramp, nx)[:3])
    res = []
    for o, (sl, bases, nn) in zip(out, sets):
        j = [b[0] for b in bases]; a = [np.array([x[i] for x in o]).reshape((len(LEN), len(AMP), len(j), -1)) for i in range(3)]
        a[0] /= s[j][:, None]; a[1] /= s[j][:, None] ** 2; res.append(a)
    return res


# ln variance (relative flux squared) and ln length (days): bounds as published
PRIORS = {'W80': (-22, -8, -8, 0), 'GJ1214': (-30, -10, -7, 2), 'HD106315': (-25, -5, -8, -3)}


def gp_mix(o, prior, sw, shared=False):
    """Average over the grid under a published prior. sw: white noise of each column (relative flux)."""
    d, var, L = o; lo, hi, l0, l1 = PRIORS[prior]; la = np.log(AMP)[:, None] + np.log(sw)[None]; h = np.log(AMP[1] / AMP[0]); ll = np.log(LEN / 24)
    ok = (la > lo / 2 - h / 2) & (la < hi / 2 + h / 2); W = np.where(ok[None], 0., -np.inf) + np.where((ll > l0 - .01) & (ll < l1 + .01), 0., -np.inf)[:, None, None]
    below = np.maximum((np.log(AMP[0]) - h / 2 + np.log(sw) - lo / 2) / h, 0)     # prior steps below the grid: counted at the lowest amplitude
    L = L + W[:, :, None]; L[:, 0] += np.log(1 + below)[None, None]                # (length, amplitude, target, column)
    if shared:
        q = np.logaddexp.reduce(L, 1); S = q.reshape(q.shape[:2] + (-1, 20)).sum(3); L = L + (np.repeat(S, 20, 2) - q)[:, None]
    L = np.where(np.isnan(L), -np.inf, L); m = L.max((0, 1)); w = np.exp(L - m); w /= w.sum((0, 1)); mu = (w * d).sum((0, 1)); return mu, np.sqrt((w * (var + (d - mu) ** 2)).sum((0, 1))), w


def rel(d, e):
    """Scatter between the 20 bins over the quoted error about the weighted mean, (..., 20) -> (...)."""
    w = 1 / e ** 2; m = (w * d).sum(-1, keepdims=True) / w.sum(-1, keepdims=True); return np.sqrt((w * (d - m) ** 2).sum(-1) / 19)
