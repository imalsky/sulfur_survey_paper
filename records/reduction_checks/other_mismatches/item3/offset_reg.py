"""Regress each Eureka-calints box flux (per wavelength bin, summed over columns) on the survey (exoTEDRF) box flux:
flux_var(t) = k * flux_survey(t) + c.  c is the difference of the two pipelines' subtracted background, k the unit conversion.
c / (number of columns * 35 rows) is a per-pixel background offset in the calints unit."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cmp_depth as C  # noqa: E402

te, we, se, ee, me, xe = C.load(C.EU)
ts, ws, ss, es, ms, xs = C.load(C.SV)
d = np.load(HERE + '/bgvar_flux.npz')
tm = C.model_fn(te, 0.118)
print('bin(um)  variant      k      c_perpix(calints unit)   c/(k*Fsurvey) [ppm]   bg(variant) perpix   survey-sky? ')
for lo, hi in ((0.86, 1.2), (1.2, 1.7), (1.7, 2.1), (2.1, 2.5), (2.5, 2.82)):
    c = (we >= lo) & (we < hi)
    good = c & np.all(np.isfinite(se), 0)
    cs = (ws >= lo) & (ws < hi)
    goods = cs & np.all(np.isfinite(ss), 0) & np.all(ms == 0, 0)
    fs = ss[:, goods].sum(1)
    ncol = good.sum()
    for v in ('mean', 'median', 'stsci_model', 'none'):
        fv = d['flux_' + v][:, good].sum(1)
        A = np.column_stack([fs, np.ones_like(fs)])
        coef, *_ = np.linalg.lstsq(A, fv, rcond=None)
        k, cc = coef
        bgv = d['bg_' + v][:, good].mean()
        print('%.2f-%.2f %-12s k=%.4f  c/pix=%8.4f  c/(k Fs)=%8.0f ppm   bg_variant/pix=%.3f  ncol=%d' % (lo, hi, v, k, cc / (ncol * 35), 1e6 * cc / (k * fs.mean()), bgv, ncol))
