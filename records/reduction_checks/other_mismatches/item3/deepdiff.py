"""Difference between the Eureka! Stage 2 median rate image (no background subtraction) and the survey's exoTEDRF Stage 2 deep frame
(background-model and 1/f corrected), as a function of the row relative to the order 1 trace, by wavelength block."""
import os

import h5py
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
R = '/home/imalsky/VULCAN_Project/sulfur_survey_paper'
med = np.load(HERE + '/med_seg1.npy')
h = fits.open(R + '/data/inhouse_reductions/WASP-96b_SOSS/exotedrf/firstpass/pipeline_outputs_directory/Stage2/jw02734002001_04101_00001_nis_deepframe.fits')
deep = np.array(h['Uninterpolated'].data, dtype='float64')
deepi = np.array(h['Interpolated'].data, dtype='float64')
model = np.load(R + '/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy')
f = h5py.File(HERE + '/data/w96b/Stage3/S3_2026-12-21_w96b_run1/ap17_bg22/S3_w96b_ap17_bg22_SpecData.h5')
tr = np.array(f['trace'][:, 0])
x = np.array(f['x'])
wave = np.array(f['wave_1d'][:, 0])
print('deepframe shape', deep.shape, 'median image shape', med.shape, 'n finite deep', np.isfinite(deep).sum())
bins = [(-60, -45), (-45, -30), (-30, -22), (-22, -17), (-17, -8), (-8, 0), (0, 8), (8, 17), (17, 22), (22, 30), (30, 45), (45, 60), (60, 90), (90, 120)]
for lo, hi in ((0.86, 1.2), (1.2, 1.7), (1.7, 2.1), (2.1, 2.5), (2.5, 2.82)):
    cols = [(xi, int(round(t))) for xi, t, w in zip(x, tr, wave) if lo <= w < hi]
    print('--- %.2f-%.2f um (%d columns): median over columns of (Eureka median image - survey deep frame), and of Eureka image, per row offset' % (lo, hi, len(cols)))
    line1, line2, line3 = [], [], []
    for a, b in bins:
        vals_d, vals_m, vals_mod = [], [], []
        for xi, c in cols:
            rr = np.arange(c + a, c + b)
            rr = rr[(rr >= 1) & (rr <= 250)]
            if len(rr) == 0:
                continue
            vals_d.append(np.nanmedian(med[rr, xi] - deep[rr, xi]))
            vals_m.append(np.nanmedian(med[rr, xi]))
            vals_mod.append(np.nanmedian(model[rr, xi]))
        line1.append('%5d:%6.2f' % (a, np.nanmedian(vals_d) if vals_d else np.nan))
        line2.append('%5.2f' % (np.nanmedian(vals_m) if vals_m else np.nan))
        line3.append('%5.2f' % (np.nanmedian(vals_mod) if vals_mod else np.nan))
    print(' dy:Eureka-survey  ', ' '.join(line1))
    print(' Eureka image      ', ' '.join(line2))
    print(' STScI model (x1)  ', ' '.join(line3))
