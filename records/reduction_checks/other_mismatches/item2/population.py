"""Do NIRSpec exposure boundaries (time gaps > 3 cadences) of other visits show level steps? Same local-step test as localstep.py,
white flux divided by a transit from the visit's own production orbit. z = step / rms of steps at pseudo-boundaries of that detector."""
import glob, json, tomllib, numpy as np, h5py, batman
P = '/home/imalsky/VULCAN_Project/sulfur_survey_paper/'
T = tomllib.load(open(P + 'code/reduction_pipeline/targets.toml', 'rb'))
N = 100
def step(t, y, g, N):
    sl = slice(g - N, g + N); tt = t[sl] - t[g]
    X = np.column_stack([np.ones(2 * N), tt, (np.arange(2 * N) >= N).astype(float)])
    c, *_ = np.linalg.lstsq(X, y[sl], rcond=None); r = y[sl] - X @ c
    return c[2], np.sqrt(np.linalg.inv(X.T @ X)[2, 2] * np.sum(r ** 2) / (2 * N - 3))
for tgt in ('TOI-1130b', 'WASP-15b', 'WASP-107b_G395H', 'HAT-P-1b', 'WASP-96b', 'WASP-166b', 'NGTS-2b', 'HAT-P-30b'):
    base = P + 'data/inhouse_reductions/' + tgt + '/'
    orb = json.load(open(base + 'orbit.json'))['detectors']
    per = T.get(tgt, {}).get('period') or T.get(tgt.split('_')[0], {}).get('period')
    for det, o in orb.items():
        fs = sorted(glob.glob(base + f'{det}/Stage3/*/ap*/S3_*SpecData.h5'))
        if not fs: continue
        h = h5py.File(fs[-1]); t = h['time'][:].astype('<f8'); op = np.ma.masked_array(h['optspec'][:], mask=h['optmask'][:].astype(bool))
        y = op.sum(1).filled(np.nan).astype('<f8'); ok = np.isfinite(y) & np.isfinite(t); t, y = t[ok], y[ok] / np.median(y[ok])
        p = batman.TransitParams(); p.t0 = o['t0_bmjd']; p.per = per; p.rp = o['rp']; p.a = o['a_rs']; p.inc = o['inc']; p.ecc = 0.; p.w = 90.; p.limb_dark = 'quadratic'; p.u = [0.1, 0.1]
        m = batman.TransitModel(p, np.ascontiguousarray(t)).light_curve(p); y = y / m
        dt = np.diff(t); gaps = [g for g in np.where(dt > 3 * np.median(dt))[0] + 1 if N + 5 < g < len(t) - N - 5]
        pos = [g for g in range(N + 5, len(t) - N - 5, 25) if all(abs(g - q) > N + 5 for q in gaps)]
        ps = np.array([step(t, y, g, N)[0] for g in pos]); sd = ps.std() if len(ps) > 3 else np.nan
        intr = np.where(m < 1 - 1e-5)[0]
        line = []
        for g in gaps:
            s, e = step(t, y, g, N)
            dc = min(abs(g - intr[0]), abs(g - intr[-1])) if len(intr) else 9999
            line.append(f'g{g}({dt[g-1]*86400:.0f}s,{dc} int from contact): {1e6*s:+.0f}+-{1e6*e:.0f} (z={s/sd:+.1f})')
        print(f'{tgt} {det} n={len(t)} pseudo rms {1e6*sd:.0f} ppm: ' + ('; '.join(line) if line else 'no gaps'))
