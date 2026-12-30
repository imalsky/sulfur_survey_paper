"""WASP-96b SOSS order 1: box extraction from the Eureka! Stage 2 calints with different column-background estimators.

Baseline V0 imitates Eureka!'s fitbg (deg 0 = clipped MEAN of the rows outside +-bg_hw of the trace). Variants change only the
background estimator; the aperture (+-17 rows around the rounded trace) and the depth fit (fixed orbit) are the same.
Run: bgvar.py extract   (writes bgvar_flux.npz)   then bgvar.py fit
"""
import glob
import os
import sys

import h5py
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cmp_depth as C  # noqa: E402

HW, BGHW = 17, 22
TAG = os.environ.get('BGVAR_VISIT', 'w96b')  # which Stage 2 product: folder name under data/
SUF = '' if TAG == 'w96b' else '_' + TAG
VARIANTS = ['mean', 'median', 'above_only', 'below_only', 'far_median', 'none', 'stsci_model']


def clipped_mean(v, nsig=5.0, niter=6):
    """Mean of v (nint, nrow) over rows with iterative clipping on the pooled MAD; nan rows ignored."""
    m = np.isfinite(v)
    for _ in range(niter):
        vv = np.where(m, v, np.nan)
        med = np.nanmedian(vv, axis=1, keepdims=True)
        sig = 1.4826 * np.nanmedian(np.abs(vv - med), axis=1, keepdims=True)
        m = m & (np.abs(v - med) <= nsig * np.maximum(sig, 1e-9))
    return np.nanmean(np.where(m, v, np.nan), axis=1)


def extract():
    f = h5py.File(C.EU)
    x = np.array(f['x'])
    tr = np.array(f['trace'][:, 0], dtype='<f8')
    files = sorted(glob.glob(HERE + '/data/' + TAG + '/Stage2/*/*calints.fits'))
    cubes, dqs = [], []
    for fn in files:
        h = fits.open(fn)
        cubes.append(np.array(h['SCI'].data, dtype='float32'))
        dqs.append(np.array(h['DQ'].data))
        h.close()
    sci = np.concatenate(cubes)
    dq = np.concatenate(dqs)
    del cubes, dqs
    sci[(dq & 1) > 0] = np.nan
    nint, ny, nx = sci.shape
    print('cube', sci.shape, flush=True)
    rows = np.arange(ny)
    model = np.load('/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy')
    medimg = np.nanmedian(sci, axis=0)
    ratio = medimg[230:250, 350:550] / model[230:250, 350:550]
    q1, q2 = np.nanpercentile(ratio, 25), np.nanpercentile(ratio, 50)
    sfac = np.nanmedian(ratio[(ratio > q1) & (ratio < q2)])
    print('stsci model scale', sfac, flush=True)
    out = {v: np.zeros((nint, len(x))) for v in VARIANTS}
    bgs = {v: np.zeros((nint, len(x))) for v in VARIANTS}
    for j, xi in enumerate(x):
        c = int(round(tr[j]))
        col = sci[:, :, xi].astype('float64')
        ap = (rows >= c - HW) & (rows <= c + HW)
        bgm = (rows >= 1) & (rows <= 250) & (np.abs(rows - c) > BGHW)
        raw = np.nansum(col[:, ap], axis=1)
        nap = np.sum(np.isfinite(col[:, ap]), axis=1)
        for v in VARIANTS:
            if v == 'mean':
                b = clipped_mean(col[:, bgm])
            elif v == 'median':
                b = np.nanmedian(col[:, bgm], axis=1)
            elif v == 'above_only':
                b = np.nanmedian(col[:, bgm & (rows > c)], axis=1)
            elif v == 'below_only':
                b = np.nanmedian(col[:, bgm & (rows < c)], axis=1)
            elif v == 'far_median':
                b = np.nanmedian(col[:, (rows >= 190) & (rows <= 250)], axis=1)
            elif v == 'stsci_model':
                mod = sfac * model[:, xi]
                out[v][:, j] = raw - np.nansum(np.where(np.isfinite(col[:, ap]), mod[ap][None, :], 0.0), axis=1)
                bgs[v][:, j] = np.mean(mod[bgm])
                continue
            else:
                b = np.zeros(nint)
            out[v][:, j] = raw - nap * b
            bgs[v][:, j] = b
    np.savez(HERE + '/bgvar_flux' + SUF + '.npz', x=x, **{'flux_' + v: out[v] for v in VARIANTS}, **{'bg_' + v: bgs[v] for v in VARIANTS})


def fit():
    te, we, se, ee, me, xe = C.load(C.EU)
    ts, ws, ss, es, ms, xs = C.load(C.SV)
    d = np.load(HERE + '/bgvar_flux' + SUF + '.npz')
    edges = np.arange(0.86, 2.82, 0.04)
    res = {}
    names = ['survey', 'eureka_optspec'] + VARIANTS
    for lo, hi in zip(edges[:-1], edges[1:]):
        row = []
        for nm in names:
            if nm == 'survey':
                t, w, s = ts, ws, ss
            elif nm == 'eureka_optspec':
                t, w, s = te, we, se
            else:
                t, w, s = te, we, d['flux_' + nm]
            c = (w >= lo) & (w < hi)
            good = c & np.all(np.isfinite(s), 0)
            if nm in ('survey', 'eureka_optspec'):
                m = ms if nm == 'survey' else me
                good = good & np.all(m == 0, 0)
            fl = s[:, good].sum(1)
            er = np.sqrt(np.abs(fl)) * 0 + (np.std(np.diff(fl)) / np.sqrt(2))  # uniform error: only the central value is used
            rp, erp, _ = C.fit(t, fl, np.full(len(fl), er))
            row.append(rp ** 2 * 1e6)
        res[0.5 * (lo + hi)] = row
    lam = np.array(list(res))
    arr = np.array([res[k] for k in res])
    np.save(HERE + '/bgvar_depths' + SUF + '.npy', np.column_stack([lam, arr]))
    print('columns:', names)
    for lo, hi in ((0.86, 1.7), (1.7, 2.82)):
        m = (lam >= lo) & (lam < hi)
        print('range', lo, hi, 'n', m.sum())
        for i, nm in enumerate(names):
            dd = arr[m, i] - arr[m, 0]
            print('   %-15s minus survey: mean %7.1f ppm  median %7.1f  rms-about-mean %6.1f' % (nm, dd.mean(), np.median(dd), dd.std()))
    print('slope of (variant - survey) ppm/um over 0.86-2.82:')
    for i, nm in enumerate(names):
        print('   %-15s %.0f' % (nm, np.polyfit(lam, arr[:, i] - arr[:, 0], 1)[0]))


if __name__ == '__main__':
    {'extract': extract, 'fit': fit}[sys.argv[1]]()
