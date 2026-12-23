"""Light curves of a visit from its Stage 3 rows for any start trim, and the published Matern-3/2 fit of every bin.
Same recipe as /scratch/imalsky/miri_err_review/ext.py (5 sigma clip against a 21-point running median, 20 bins of 0.25 um, row 352 left out)
and the same likelihood, grid and priors as compare/code/lib.py; the only new parts are the trim, the 13 sets of bin edges and the best likelihood.
Depth signs: a positive number is a deeper transit."""
import sys, glob, warnings
sys.path[:0] = ['/scratch/imalsky/miri_method/compare/code']; sys.path.append('/scratch/imalsky/miri_err_review')
warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, celerite2, rl
from lib import VISITS, RATES, LEN, AMP, WAVE, KF, PRIORS, kernel, rel
rms = lambda a: float(np.sqrt(np.mean(np.asarray(a) ** 2)))


class V: pass


def prep(v, cut_h=None, s3=None, shifts=range(-6, 7), end_h=0.):
    """cut_h: hours removed from the start (None: production). s3: another Stage 3 file of the same visit."""
    L = rl.load(v); o = V(); o.v = v
    if s3:
        import xarray as xr
        d = xr.open_dataset(s3).sortby('x'); assert np.array_equal(d.time.values.astype(float), L['t'])
        L.update(d=d, x=d.x.values, wave=d.wave_1d.values.astype(float), opt=d.optspec.values.astype(float), optmask=d.optmask.values)
    k = L['keep'].copy(); tt = (L['t'] - L['t'][0]) * 24
    if cut_h is not None: k[:np.argmax(k)] = True; k &= tt >= cut_h - 1e-9
    k &= tt <= tt[-1] - end_h; t = L['t'][k]; f = np.where(L['optmask'], np.nan, L['opt'])[k].astype(float); D0 = np.median(L['prod'][:, 0]) * 1e-6
    s = 1.4826 * np.nanmedian(abs(np.diff(f, axis=0)), 0) / 2 ** .5; m = pd.DataFrame(f).rolling(21, center=True, min_periods=5).median().to_numpy()
    bad = np.logical_or(abs(f - m) > 5 * s, np.logical_not(np.isfinite(f))); f = np.where(bad, m, f); o.nbad = bad.mean()
    w, x = L['wave'], L['x']; use = (w >= 5) & (w < 10) & (x != 352); b0 = ((w - 5) / .25).astype(int); X = x[use]
    br = np.array([X[b0[use] == 0].max() + .5] + [X[b0[use] == i].min() - .5 for i in range(20)]); Y = []
    l0 = np.stack([rl.shape(L, a, t, D0)[1] for a in WAVE], 1)
    for q in [0] + [i for i in shifts if i]:
        b = np.clip(br + q, X.min() - .5, X.max() + .5)
        for j in range(20):
            i = use & (x < b[j]) & (x > b[j + 1]); y = f[:, i].sum(1); Y.append(np.log(y / np.median(y)) - l0[:, j])
    Y = np.stack(Y, 1); q0 = rl.shape(L, 6.9, t, D0)[0]; o.dur = np.ptp(t[q0 / q0.max() > .01]) if v != 'HD209458b' or cut_h is None else np.nan
    full = rl.shape(L, 6.9, L['t'], D0)[0]; o.dur = np.ptp(L['t'][full / full.max() > .01]); Q, pos = [], []
    for c in KF:
        a = rl.shape(L, 6.9, t, D0, shift=c * o.dur)[0]
        if a.max() > 0 and (a > .5 * a.max()).sum() > .35 * (q0 > .5 * q0.max()).sum(): Q.append(a); pos.append(c)
    Q = np.stack(Q, 1); xy = np.stack([L['d'].centroid_y.values[k], L['d'].centroid_sy.values[k]], 1).astype(float)
    md = np.nanmedian(xy, 0); sc = 1.4826 * np.nanmedian(abs(xy - md), 0); xy = (xy - md) / sc; xy = np.where(abs(xy) < 6, xy, 0); h = (t - L['t'][0]) * 24
    if v == 'HD209458b':
        n = len(t) // 4 * 4; g = lambda a: a[:n].reshape((n // 4, 4) + a.shape[1:]).mean(1); h, Y, q0, Q, xy = map(g, (h, Y, q0, Q, xy))
    o.t, o.Y, o.q0, o.Q, o.xy, o.pos, o.n = h, Y - Y.mean(0), q0, Q, xy, np.array(pos), len(h); o.D0 = D0; o.L = L; o.dt = np.median(np.diff(h)); o.xyscale = sc
    o.sw = 1.4826 * np.median(abs(np.diff(o.Y, axis=0)), 0) / 2 ** .5; o.span = np.ptp(h); o.fl = np.array([np.median(f[:, use & (x < br[j]) & (x > br[j + 1])].sum(1)) for j in range(20)])
    o.inside = q0 > .01 * q0.max(); o.pre_h = h[o.inside][0] - h[0]; return o


def fit(o, ramp, xy=False, Y=None, prior='W80', linear=True, extra=None, targets=None, white=False, quad=False, rates=RATES, keep=False):
    """Depths (ppm above D0) and errors [real transit, fake dips..., then position and width coefficients if xy] for every column, ln evidence and best ln likelihood
    of the real-transit fit under the published prior. Linear terms, ramp rate (uniform) and noise scale are integrated out."""
    Y = o.Y if Y is None else Y; sw = 1.4826 * np.median(abs(np.diff(Y, axis=0)), 0) / 2 ** .5; y = Y / sw; n = o.n; x = (o.t - o.t.mean()) / o.span
    nu = [np.ones(n)] + ([x] if linear else []) + ([x * x] if quad else []) + (list(o.xy.T) if xy else []) + (list(extra.T) if extra is not None else []); R = [np.exp(-r * (o.t - o.t[0])) for r in rates] if ramp else []
    X = np.concatenate([-o.q0[:, None], -o.Q, np.stack(nu + R, 1)], 1); nd = 1 + len(o.pos); nn = len(nu); nr = len(rates) if ramp else 1; s = np.sqrt((X ** 2).mean(0)); X = X / s; ns = list(range(nd, nd + nn))
    ix = nd + 1 + linear + quad; T = [[0] + ns] + [[j, 0] + ns for j in range(1, nd)] + ([[i, 0] + [a for a in ns if a != i] for i in (ix, ix + 1)] if xy else [])
    if targets is not None: T = [T[i] for i in targets]
    lo, hi, l0, l1 = PRIORS[prior]; h = np.log(AMP[1] / AMP[0]); lw = np.log(sw); below = np.maximum((np.log(AMP[0]) - h / 2 + lw - lo / 2) / h, 0); acc = []; grid = []
    LL = [r for r in LEN if l0 - .01 < np.log(r / 24) < l1 + .01] if not white else [1.]; AA = AMP if not white else [None]
    for r in LL:
        for ia, a in enumerate(AA):
            if white: KX, ld, Ky = X, 0., y; W = np.zeros(len(sw))
            else:
                la = np.log(a) + lw; W = np.where((la > lo / 2 - h / 2) & (la < hi / 2 + h / 2), 0., -np.inf) + (np.log(1 + below) if ia == 0 else 0)
                g = celerite2.GaussianProcess(kernel('mat', a, r), t=o.t, yerr=1.); KX = g.apply_inverse(X); ld = np.log(g._d).sum(); Ky = g.apply_inverse(y)
            G = X.T @ KX; b = KX.T @ y; yy = (y * Ky).sum(0)
            for q in range(nr):
                D, S, E, P = [], [], [], []
                for base in T:
                    c = base + ([nd + nn + q] if ramp else []); C = np.linalg.cholesky(G[np.ix_(c, c)]); Ci = np.linalg.inv(C); u = Ci @ b[c]; df = n - len(c); rss = yy - (u * u).sum(0)
                    D.append(Ci[:, 0] @ u); S.append((Ci[:, 0] ** 2).sum() * rss / df); E.append(-df / 2 * np.log(rss) - ld / 2 - np.log(np.diag(C)).sum() + W + (np.log(rates[q]) if ramp else 0)); P.append(-n / 2 * np.log(rss / n) - ld / 2 + np.where(np.isfinite(W), 0, -np.inf))
                acc.append((D, S, E, P)); grid.append((r, a, rates[q] if ramp else np.nan))
    D, S, E, P = [np.array([z[i] for z in acc]) for i in range(4)]; m = E.max(0); w = np.exp(E - m); sm = w.sum(0); w /= sm; mu = (w * D).sum(0); e = np.sqrt((w * (S + (D - mu) ** 2)).sum(0)); j = np.array([b[0] for b in T])
    out = V(); out.d = mu * sw / s[j][:, None] * 1e6; out.e = e * sw / s[j][:, None] * 1e6; out.nd = nd; out.lnev = (m + np.log(sm))[0]; out.lnmax = P[:, 0].max(0); ib = P[:, 0].argmax(0); out.best = np.array([grid[i] for i in ib], float)
    if ramp: gr = np.array(grid, float)[:, 2]; out.ratepost = np.stack([w[:, 0][gr == r].sum(0) for r in rates])
    if keep: out.w, out.grid = w[:, 0], np.array(grid, float)
    return out


def score(d, e, sel=None):
    """Fake-dip scatter over error, median over positions, for each set of 20 bins. d, e: (positions, 20 x sets)."""
    d, e = d if sel is None else d[sel], e if sel is None else e[sel]; out = []
    for i in range(0, d.shape[1], 20):
        k = i + np.flatnonzero(np.isfinite(d[:, i:i + 20]).all(0)); a, w = d[:, k], 1 / e[:, k] ** 2; m = (w * a).sum(1, keepdims=True) / w.sum(1, keepdims=True); out.append(np.median(np.sqrt((w * (a - m) ** 2).sum(1) / (len(k) - 1))))
    return np.array(out)


def slope(d, e):
    """Straight line in wavelength, ppm per um, weighted, and its error."""
    A = np.stack([np.ones(20), WAVE - 7.5], 1) / e[:, None]; N = np.linalg.inv(A.T @ A); return (N @ A.T @ (d / e))[1], N[1, 1] ** .5
