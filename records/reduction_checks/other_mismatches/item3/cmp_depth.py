"""Fixed-orbit per-bin depth from two Stage 3 products of WASP-96b SOSS order 1 (Eureka!-alone vs survey exoTEDRF)."""
import json, os, numpy as np, h5py, batman
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__))
R = '/home/imalsky/VULCAN_Project/sulfur_survey_paper'
EU = HERE + '/data/w96b/Stage3/S3_2026-12-21_w96b_run1/ap17_bg22/S3_w96b_ap17_bg22_SpecData.h5'
SV = R + '/data/inhouse_reductions/WASP-96b_SOSS/order1/Stage3/S3_2026-12-18_wasp96b_soss_order1_run1/ap0_bg0/S3_wasp96b_soss_order1_ap0_bg0_SpecData.h5'
orb = json.load(open(R + '/data/inhouse_reductions/WASP-96b_SOSS/compare.json'))['orbit']['order1']
PER = 3.4252602


def load(path):
    f = h5py.File(path)
    spec = np.array(f['optspec'][:, :, 0], dtype='<f8')
    err = np.array(f['opterr'][:, :, 0], dtype='<f8')
    msk = np.array(f['optmask'][:, :, 0])
    w = np.array(f['wave_1d'], dtype='<f8')
    w = w[:, 0] if w.ndim == 2 else w
    t = np.array(f['time'], dtype='<f8')
    extra = {k: np.array(f[k][:, :, 0], dtype='<f8') for k in ('skylev', 'stdspec') if k in f}
    return t, w, spec, err, msk, extra


def model_fn(t, rp, u=(0.30, 0.25)):
    p = batman.TransitParams()
    p.t0 = orb['t0_bjd_tdb'] - 2400000.5
    p.per = PER
    p.rp = rp
    p.a = orb['a_rs']
    p.inc = orb['inc']
    p.ecc = 0.
    p.w = 90.
    p.u = list(u)
    p.limb_dark = 'quadratic'
    return batman.TransitModel(p, t).light_curve(p)


def fit(t, f, e):
    f0 = np.median(f)
    y = f / f0
    s = e / f0
    tt = t - t.mean()

    def res(x):
        return (y - (x[1] + x[2] * tt) * model_fn(t, x[0])) / s

    r = least_squares(res, [0.118, 1., 0.], x_scale=[0.01, 0.01, 0.01])
    J = r.jac
    cov = np.linalg.inv(J.T @ J) * max(1., np.sum(r.fun ** 2) / (len(y) - 3))
    return r.x[0], np.sqrt(cov[0, 0]), r.x


if __name__ == '__main__':
    te, we, se, ee, me, xe = load(EU)
    ts, ws, ss, es, ms, xs = load(SV)
    print('Eureka ints', len(te), 'wave', we.min(), we.max(), 'time', te[0], te[-1])
    print('survey ints', len(ts), 'wave', np.nanmin(ws), np.nanmax(ws), ts[0], ts[-1])
    print('time diff', np.max(np.abs(te - ts)) if len(te) == len(ts) else 'len differ')
    edges = np.arange(0.86, 2.82, 0.04)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        row = [0.5 * (lo + hi)]
        for (t, w, s, e, m) in ((te, we, se, ee, me), (ts, ws, ss, es, ms)):
            c = (w >= lo) & (w < hi)
            good = c & np.all(np.isfinite(s), 0) & np.all(m == 0, 0)
            fl = s[:, good].sum(1)
            er = np.sqrt((e[:, good] ** 2).sum(1))
            ok = np.isfinite(fl) & np.isfinite(er) & (er > 0)
            rp, erp, x = fit(t[ok], fl[ok], er[ok])
            row += [rp ** 2 * 1e6, 2 * rp * erp * 1e6, good.sum()]
        out.append(row)
    o = np.array(out)
    np.save(HERE + '/cmp_depth.npy', o)
    d = o[:, 1] - o[:, 4]
    print('eureka-survey depth difference (ppm), 0.04 um bins: mean %.0f rms %.0f' % (d.mean(), d.std()))
    for lo, hi in ((0.86, 1.7), (1.7, 2.82)):
        m = (o[:, 0] >= lo) & (o[:, 0] < hi)
        print(lo, hi, 'mean diff %.0f median %.0f n=%d; median err %.0f' % (d[m].mean(), np.median(d[m]), m.sum(), np.median(o[m, 2])))
    print('slope ppm/um', np.polyfit(o[:, 0], d, 1)[0])
    for r in o[::4]:
        print('%.2f eu %.0f sv %.0f diff %.0f err %.0f ncol %d/%d' % (r[0], r[1], r[4], r[1] - r[4], r[2], r[3], r[6]))
