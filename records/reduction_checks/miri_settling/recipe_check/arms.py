"""Depths, errors and fake-dip scores of one visit's Stage 3 variants against production, with the Matern-3/2 process per bin.
arms.py VISIT NAME=STAGE3_GLOB ...   The Stage 4 bins, orbit, limb darkening, trims and ramp are production's."""
import glob, os, sys
os.environ.setdefault('OMP_NUM_THREADS', '1')
sys.path[:0] = ['/scratch/imalsky/miri_method/compare/code', '/scratch/imalsky/miri_err_review']
import numpy as np, pandas as pd, xarray as xr
import rl, lib
from multiprocessing import Pool
OUT = '/scratch/imalsky/miri_method/arms/'
v = sys.argv[1]; L = rl.load(v); k = L['keep']; t = L['t'][k]; ED = np.arange(5, 10.01, .25); D0 = np.median(L['prod'][:, 0]) * 1e-6
l0 = np.stack([rl.shape(L, a + .125, t, D0)[1] for a in ED[:-1]], 1); q0 = rl.shape(L, 6.9, t, D0)[0]; dur = np.ptp(t[q0 / q0.max() > .01]); fin0 = np.arange(-2.6, 2.61, .1)
Q = np.stack([rl.shape(L, 6.9, t, D0, shift=x * dur)[0] for x in fin0], 1)
ok = [(Q[:, j] > .5 * Q[:, j].max()).sum() > .35 * (q0 > .5 * q0.max()).sum() if Q[:, j].max() > 0 else False for j in range(len(fin0))]


def curves(opt, mask, x, wave, shift):
    """Log light curves of the 20 bins, all edges moved by whole rows, cleaned as ext.py does."""
    f = np.where(mask, np.nan, opt)[k].astype(float); s = 1.4826 * np.nanmedian(abs(np.diff(f, axis=0)), 0) / 2 ** .5
    m = pd.DataFrame(f).rolling(21, center=True, min_periods=5).median().to_numpy(); f = np.where(np.logical_or(abs(f - m) > 5 * s, np.logical_not(np.isfinite(f))), m, f)
    Y, fl = [], []
    for a in ED[:-1]:
        i = np.flatnonzero((wave >= a) & (wave < a + .25)) + shift; i = i[i < len(x)]; i = i[x[i] != 352]; y = f[:, i].sum(1); Y.append(np.log(y / np.median(y))); fl.append(np.median(y))
    return np.stack(Y, 1), np.array(fl)


def job(a):
    name, path, shift = a; d = xr.open_dataset(path).sortby('x'); tt = d.time.values.astype(float)
    assert len(tt) == len(L['t']) and np.allclose(tt, L['t'], atol=1e-6, rtol=0), (name, len(tt), len(L['t']))
    Y, fl = curves(d.optspec.values.astype(float), d.optmask.values, d.x.values, d.wave_1d.values.astype(float), shift)
    p = f'{OUT}tmp_{name}_{shift}/'; os.makedirs(p, exist_ok=True); np.savez(p + v + '.npz', t=t, Y=Y - l0, q0=q0, Q=Q[:, ok], fin=fin0[ok], dur=dur, ramp=L['ramp'], fl=fl)
    lib.D = p; V = lib.Visit(v); os.remove(p + v + '.npz'); os.rmdir(p); X, nt, _, _ = V.design(); n = 1 + len(V.pos); sw = V.sw; B = V.bases(nt, 2, range(n))
    dw, ew, _ = lib.white(X, V.Y / sw, B, nt, 2, V.ramp); o = lib.gp_scan(V, X, V.Y / sw, [(slice(0, 20), B, 2)], nt, 2, 'mat')[0]; dg, eg, _ = lib.gp_mix(o, 'W80', sw)
    return name, shift, D0 * 1e6 - dw[0] * sw * 1e6, ew[0] * sw * 1e6, np.median(lib.rel(dw[1:], ew[1:])), D0 * 1e6 - dg[0] * sw * 1e6, eg[0] * sw * 1e6, np.median(lib.rel(dg[1:] * sw, eg[1:] * sw)), np.median(sw) * 1e6, fl


if __name__ == '__main__':
    A = {'production': glob.glob(rl.P + f'data/inhouse_reductions/{v}_MIRI_LRS/mirimage/Stage3/*/ap*/*SpecData.h5')[0]}
    for s in sys.argv[2:]: n, g = s.split('=', 1); h = glob.glob(g); assert len(h) == 1, (n, h); A[n] = h[0]
    with Pool(int(os.environ.get('NP', 8))) as P: R = P.map(job, [(n, p, s) for n, p in A.items() for s in range(-6, 7)], 1)
    G = {(r[0], r[1]): r for r in R}; ref = G['production', 0]; wv = ED[:-1] + .125
    print(v, 'depth 0.25 um bins, 5-10 um; change is arm minus production, GP fit')
    for n in A:
        r = G[n, 0]; dd = r[5] - ref[5]; w = 1 / ref[6] ** 2; b = np.polyfit(wv, dd, 1, w=1 / ref[6]); m = (w * dd).sum() / w.sum()
        print(f'{n:12s} mean {m:+7.1f} rms {np.sqrt(((dd - m) ** 2).mean()):5.1f} max {abs(dd - m).max():5.1f} slope {b[0]:+6.1f} ppm/um | rms in sigma {np.sqrt((((dd - m) / ref[6]) ** 2).mean()):.2f} | GP err {np.median(r[6]):5.0f} white err {np.median(r[3]):5.0f} point noise {r[8]:5.0f} | score GP {r[7]:.2f}, 13 shifts {np.mean([G[n, s][7] for s in range(-6, 7)]):.2f} | white {r[4]:.2f}, {np.mean([G[n, s][4] for s in range(-6, 7)]):.2f}')
        print('   change per bin', ' '.join(f'{x:+.0f}' for x in dd))
    np.savez(OUT + v + '_arms.npz', wave=wv, names=list(A), depth=[G[n, 0][5] for n in A], err=[G[n, 0][6] for n in A])
