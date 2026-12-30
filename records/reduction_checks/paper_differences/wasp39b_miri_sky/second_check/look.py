import glob
import os

import h5py
import numpy as np
from astropy.io import fits

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
Z = P + "/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo"
for f in sorted(glob.glob(Z + "/ExtendedFigure1*/*.npy")):
    a = np.load(f, allow_pickle=False)
    print(os.path.basename(f), a.shape, a.dtype, np.nanmin(a), np.nanmedian(a), np.nanmax(a))
for f in sorted(glob.glob(Z + "/Figure1*/*.h5")) + sorted(glob.glob(Z + "/Figure2*/spectra/*.h5")):
    print(os.path.basename(f))
    with h5py.File(f, "r") as h:
        h.visititems(lambda n, o: print("  ", n, getattr(o, "shape", ""), getattr(o, "dtype", ""), {k: str(v)[:80] for k, v in o.attrs.items() if "units" in k or "name" in k}))
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_sky/calints/S2_2026-12-22_wasp39b_miri_lrs_mirimage_run1/"
for f in [glob.glob(Z + "/ExtendedFigure1*/*.fits")[0], S + "jw02783001001_04103_00001-seg002_mirimage_calints.fits"]:
    with fits.open(f) as h:
        h.info()
        H = h[0].header
        for k in H:
            if k.startswith(("S_", "R_FLAT", "R_GAIN", "R_PHOTOM", "CAL_VER", "CRDS_CTX", "NGROUPS", "NINTS", "INTSTART", "INTEND", "SUBARRAY", "EFFINT", "TGROUP")):
                print(k, H[k])
        print(h["SCI"].header.get("BUNIT"))
d = np.load(P + "/data/miri_blank_skies/blank_skies.npz")
for k in d:
    print(k, d[k].shape, d[k].dtype)
