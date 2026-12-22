"""Do old-jwst rateints carry finite reference-pixel rates (the 'ref = 0' assumption of the refpix-b arms)?
Run calwebb_detector1 of jwst 1.12.2 (the oldest on disk) on segment 1 with CRDS context 1093 and report the
reference-pixel values of the rateints. Output deleted after.
usage: j1122_refpix.py"""
import os, shutil
import numpy as np
from jwst.pipeline import Detector1Pipeline
I = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3"
out = f"{I}/work/j1122"
os.makedirs(out, exist_ok=True)
r = Detector1Pipeline.call("/scratch/imalsky/parked_uncal/GJ3470b_F322W2/uncal/jw01185016001_04103_00001-seg001_nrcalong_uncal.fits",
                           output_dir=out, save_results=False, steps={"jump": {"rejection_threshold": 6.0, "maximum_cores": "none"}, "ramp_fit": {"maximum_cores": "none"}})
ri = r[1] if isinstance(r, (list, tuple)) else r
d, dq = np.asarray(ri.data), np.asarray(ri.dq)
ref = (dq[0] & (1 << 31)) > 0
v = d[:, ref]
print("jwst 1.12.2 / ctx", os.environ.get("CRDS_CONTEXT"), "rateints shape", d.shape)
print("reference pixels: finite fraction", np.isfinite(v).mean(), "exact zero fraction", (v == 0).mean(),
      "median", np.nanmedian(v), "std", np.nanstd(v))
rows = d[:, :4, 4:2044]
print("rows 0-3: per-int per-amp mean, first 3 ints:", [[float(np.nanmean(rows[i][:, 512 * a:512 * a + 508])) for a in range(4)] for i in range(3)])
shutil.rmtree(out)
