"""The refpix-b reading of Pegasus on old-jwst rateints: jwst 1.12.2 (oldest on disk; their 1.10.2 is not) with CRDS
context 1093 writes finite reference-pixel rates (j1122_refpix.py on segment 1: 97.8% finite, none exactly 0), not
the 0 the refpix-b arms assumed. Per segment, run calwebb_detector1 (jump threshold 6), read the rateints and save
per integration, per amplifier and column parity, the plain and the 3-sigma-clipped mean of reference rows 0-3
(science columns 4-2043), with the integration mid-times. Each segment's rateints is deleted after reading.
usage: j1122_refts.py SEG"""
import glob
import os
import shutil
import sys

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from jwst.pipeline import Detector1Pipeline

I = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
seg = int(sys.argv[1])
out = f"{I}/work/j1122_s{seg}"
os.makedirs(out, exist_ok=True)
src = f"/scratch/imalsky/parked_uncal/GJ3470b_F322W2/uncal/jw01185016001_04103_00001-seg{seg:03d}_nrcalong_uncal.fits"
Detector1Pipeline.call(src, output_dir=out, save_results=True,
                       steps={"jump": {"rejection_threshold": 6.0, "maximum_cores": "none"}, "ramp_fit": {"maximum_cores": "none"}})
f = glob.glob(f"{out}/*rateints.fits")
assert len(f) == 1, f
with fits.open(f[0]) as h:
    d = h["SCI"].data.astype(np.float64)
    tmid = h["INT_TIMES"].data["int_mid_BJD_TDB"].copy()
    ver = h[0].header["CAL_VER"]
ref = d[:, :4]
plain = np.empty((len(d), 4, 2))
clip = np.empty((len(d), 4, 2))
for a in range(4):
    for par in (0, 1):
        c0 = max(512 * a, 4)
        c1 = min(512 * a + 512, 2044)
        cols = np.arange(c0 + ((par - c0) % 2), c1, 2)
        v = ref[:, :, cols].reshape(len(d), -1)
        plain[:, a, par] = np.nanmean(v, axis=1)
        clip[:, a, par] = [sigma_clipped_stats(x, sigma=3)[0] for x in v]
np.savez(f"{I}/logs/j1122_ref_seg{seg:03d}.npz", t=tmid, plain=plain, clip=clip)
print(f"seg {seg} cal_ver {ver} nint {len(d)} finite {np.isfinite(ref).mean():.4f} plain mean {np.nanmean(plain):+.3f} "
      f"std {np.nanstd(plain):.3f} clip mean {np.nanmean(clip):+.4f} std {np.nanstd(clip):.4f} DN/s", flush=True)
shutil.rmtree(out)
