"""Check the STScI SOSS background model against the Eureka! Stage 2 median rate image, and compare Eureka!'s column estimate with it."""
import glob
import os

import h5py
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
R = '/home/imalsky/VULCAN_Project/sulfur_survey_paper'
model = np.load(R + '/records/published_spectra/raw/zenodo_19356398/unpacked/Reduction/model_background256.npy')
print('model', model.shape, np.nanmedian(model))
med = np.load(HERE + '/med_seg1.npy')  # median rate image of segment 1 (256, 2048)
print('median image', med.shape)
f = h5py.File(HERE + '/data/w96b/Stage3/S3_2026-12-21_w96b_run1/ap17_bg22/S3_w96b_ap17_bg22_SpecData.h5')
tr = np.array(f['trace'][:, 0])
x = np.array(f['x'])
wave = np.array(f['wave_1d'][:, 0])
# exoTEDRF reference region (SUBSTRIP256): rows 230-250, columns 350-550
xl, xu, yl, yu = 230, 250, 350, 550
ratio = med[xl:xu, yl:yu] / model[xl:xu, yl:yu]
q1, q2 = np.nanpercentile(ratio, 25), np.nanpercentile(ratio, 50)
s = np.nanmedian(ratio[(ratio > q1) & (ratio < q2)])
print('scale factor (exoTEDRF recipe, rate image):', s, ' ratio spread', np.nanpercentile(ratio, [5, 50, 95]))
# how well does model*s describe the data in rows away from the star, by column block?
for lam in (0.9, 1.2, 1.6, 2.0, 2.4, 2.7):
    j = np.argmin(abs(wave - lam))
    xi = x[j]
    c = int(round(tr[j]))
    rows = np.arange(256)
    far = (rows >= 150) & (rows <= 250)
    d = med[:, xi]
    m = model[:, xi] * s
    print('lam %.1f x %d trace %d  data far-median %.3f model*s far-median %.3f ; data bg rows(|dy|>22,1..250) median %.3f mean %.3f ; model*s same rows mean %.3f' % (
        lam, xi, c, np.nanmedian(d[far]), np.nanmedian(m[far]),
        np.nanmedian(d[(rows >= 1) & (rows <= 250) & (abs(rows - c) > 22)]), np.nanmean(d[(rows >= 1) & (rows <= 250) & (abs(rows - c) > 22)]),
        np.nanmean(m[(rows >= 1) & (rows <= 250) & (abs(rows - c) > 22)])))
