"""Does Eureka!'s fixed 5 sigma cut in time (ff_outlier True, bg_thresh [5,5]) reach the transit of the other visits? Synthetic brightest-pixel series with each
visit's real times, depth, ramp and noise, through Eureka!'s own sigrej; and how large a hit must be to be removed."""
from prep import *
from eureka.S3_data_reduction import sigrej
import xarray as xr
rng = np.random.default_rng(3)
for v in VISITS:
    L = rl.load(v); t = L['t']; D0 = np.median(L['prod'][:, 0]) * 1e-6; k = L['keep']; f = np.where(L['optmask'], np.nan, L['opt']); w = np.flatnonzero((L['wave'] > 5) & (L['wave'] < 10)); n = 1.4826 * np.nanmedian(abs(np.diff(f[k][:, w], axis=0)), 0) / 2 ** .5 / np.nanmedian(f[k][:, w], 0); j = w[np.argmin(n)]
    s = n.min() / .35 ** .5; tr = pd.Series(f[:, j] / np.nanmedian(f[k, j])).rolling(41, center=True, min_periods=5).median().bfill().ffill().to_numpy()      # the measured trend of the row with the least noise: ramp and transit
    y = tr[:, None, None] + s * rng.standard_normal((len(t), 20, 20)); m0 = np.zeros(y.shape, bool); hit = rng.random(y.shape) < 1e-3; A = {}
    for h in (0, 7, 15, 30):
        z = y + h * s * hit; b = sigrej.sigrej(z, [5, 5], m0.copy(), None); b = np.asarray(b).astype(bool); q = rl.shape(L, 6.9, t, D0)[0]; i = q > .5 * q.max(); e = (t - t[0]) * 24 < .5
        A[h] = 'false: in transit %.1e, out %.1e, first 30 min %.1e' % (b[i].mean(), b[np.logical_not(np.logical_or(i, e))].mean(), b[e].mean()) if h == 0 else '%d sigma hits removed %.2f' % (h, b[hit].mean())
    print(v, 'pixel noise %.4f, depth %.1f of it |' % (s, D0 / s), ' | '.join(A.values()))
