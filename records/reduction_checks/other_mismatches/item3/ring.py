"""Transit depth of the light at different distances from the trace (Eureka! Stage 2 calints, WASP-96b order 1, red columns).
For each distance band (|dy| rows from the rounded trace) the column-summed flux minus the far-row sky median gives a time series;
its in-transit/out-of-transit ratio is compared with the core's. Also the same ratio for the sky median itself."""
import glob
import os
import sys

import h5py
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cmp_depth as C  # noqa: E402

TAG = os.environ.get('BGVAR_VISIT', 'w96b')
f = h5py.File(C.EU)
x = np.array(f['x'])
tr = np.array(f['trace'][:, 0], dtype='<f8')
wave = np.array(f['wave_1d'][:, 0], dtype='<f8')
files = sorted(glob.glob(HERE + '/data/' + TAG + '/Stage2/*/*calints.fits'))
sci = np.concatenate([np.array(fits.getdata(fn, 'SCI'), dtype='float32') for fn in files])
dq = np.concatenate([np.array(fits.getdata(fn, 'DQ')) for fn in files])
sci[(dq & 1) > 0] = np.nan
te = np.array(f['time'], dtype='<f8')
tm = C.model_fn(te, 0.118)
intr = tm < 1 - 0.0145 * 0.9
oot = tm == 1
rows = np.arange(256)
bands = [(0, 5), (5, 10), (10, 17), (17, 22), (22, 30), (30, 45), (45, 70)]
for lo, hi in ((0.86, 1.2), (1.2, 1.7), (1.7, 2.1), (2.1, 2.5), (2.5, 2.82)):
    cols = [(xi, int(round(t))) for xi, t, w in zip(x, tr, wave) if lo <= w < hi]
    far = {}
    series = {b: np.zeros(len(te)) for b in bands}
    sky = np.zeros(len(te))
    for xi, c in cols:
        col = sci[:, :, xi].astype('float64')
        sk = np.nanmedian(col[:, 190:250], axis=1)
        sky += sk
        for b in bands:
            sel = ((np.abs(rows - c) >= b[0]) & (np.abs(rows - c) < b[1]) & (rows >= 1) & (rows <= 250))
            series[b] += np.nansum(col[:, sel] - sk[:, None], axis=1)
    line = []
    for b in bands:
        s = series[b]
        r = s[intr].mean() / s[oot].mean() - 1
        line.append('|dy| %d-%d: oot/col-row %.3f depth %.0f ppm' % (b[0], b[1], s[oot].mean() / len(cols) / (2 * (b[1] - b[0])), -r * 1e6))
    r = sky[intr].mean() / sky[oot].mean() - 1
    print('--- %.2f-%.2f um: far-row sky level %.3f per pixel, change in transit %.0f ppm' % (lo, hi, sky[oot].mean() / len(cols), r * 1e6))
    print('\n'.join('   ' + l for l in line))
