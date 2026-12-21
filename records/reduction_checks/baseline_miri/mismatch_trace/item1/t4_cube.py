"""T4a: raw-ramp slope cube (window groups 1-99) for rows 130-400, all 72 columns, one visit. usage: t4_cube.py TARGET OUT.npy"""
import sys, glob, numpy as np, astropy.io.fits as fits
tgt, out = sys.argv[1], sys.argv[2]
P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions'
fs = sorted(glob.glob(f'{P}/{tgt}/uncal/*mirimage_uncal.fits'))
R0, R1 = 130, 400
with fits.open(fs[0], memmap=False) as h: ng = h['SCI'].header['NAXIS3']
a, b = 1, ng - 1
k = np.arange(a, b, dtype=np.float64); kk = k - k.mean(); wt = np.zeros(ng, np.float32); wt[a:b] = (kk / (kk**2).sum()).astype(np.float32)
cubes = []
for fn in fs:
    with fits.open(fn, memmap=False) as h:
        d = h['SCI'].data[:, :, R0:R1, :]
    n = d.shape[0]; flat = d.reshape(n, ng, -1)
    cubes.append(np.stack([(wt @ flat[i]).reshape(R1 - R0, 72) for i in range(n)]).astype(np.float32))
    print(fn.split('/')[-1], n, flush=True)
np.save(out, np.concatenate(cubes))
