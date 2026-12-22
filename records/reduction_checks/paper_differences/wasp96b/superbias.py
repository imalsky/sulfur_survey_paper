"""Custom superbias as exoTEDRF utils.make_custom_superbias: bn.nanmedian over all integrations of group 0 of
both segments' uncal files. usage: superbias.py DET -> /scratch/imalsky/w96on/superbias_<det>.npy"""
import glob, sys
import bottleneck as bn
import numpy as np
from astropy.io import fits
DET = sys.argv[1]
fs = sorted(glob.glob(f"/scratch/imalsky/w96on/uncal/*_{DET}_uncal.fits"))
assert len(fs) == 2, fs
g0 = np.concatenate([fits.getdata(f)[:, 0] for f in fs])
np.save(f"/scratch/imalsky/w96on/superbias_{DET}.npy", bn.nanmedian(g0, axis=0))
print(DET, g0.shape)
