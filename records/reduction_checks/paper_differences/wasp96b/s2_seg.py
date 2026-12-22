"""exoTEDRF Stage 2 + box extraction on the seg001 rateints of one s1_seg.py run, for the exoTEDRF in this
interpreter: AssignWCS, Extract2D, SourceType, WaveCorr, OneOverF (integration level, median, mask 16), BadPix,
Tracing (edgetrigger on the seg001 deep stack), box extraction. The 1D output is put on detector columns.
Options (comma list key=value): sthr (BadPix space threshold, 15), tthr (BadPix time threshold, 10), box (BadPix
box_size, 5), badpix=1|0, width (box width, 8), trace=edge|fixed (fixed: the round-2 full-visit nominal centroids,
round2/out/nom_<det>.npz ypos).
BadPix baseline_ints [60, -10] as round 2 (over seg001 alone: integrations 0-59 and 66-75).
usage: s2_seg.py DET S1NAME OUTNAME OPTIONS  -> overnight/wasp96b/out/<OUTNAME>_<det>.npz (flux 76 x 2048)
"""
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
from jwst import datamodels

from exotedrf import stage1, stage2, stage3, utils

DET, S1, NAME, OPTS = sys.argv[1:5]
opt = dict(kv.split("=") for kv in OPTS.split(",")) if OPTS else {}
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/wasp96b/out"
os.makedirs(OUT, exist_ok=True)
od = f"/scratch/imalsky/w96on/s2tmp_{DET}_{NAME}/"
os.makedirs(od, exist_ok=True)
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


files = sorted(glob.glob(f"/scratch/imalsky/w96on/s1/{S1}/*seg001_{DET}_rateints.fits"))
assert len(files) == 1, files
res = [datamodels.open(f) for f in files]
res = stage2.AssignWCSStep(res, output_dir=od).run(save_results=False)
res = stage2.Extract2DStep(res, output_dir=od).run(save_results=False)
res = stage2.SourceTypeStep(res, output_dir=od).run(save_results=False)
res = stage2.WaveCorrStep(res, output_dir=od).run(save_results=False)
x0 = int(getattr(res[0], "xstart", 1) or 1) - 1
assert res[0].data.shape[-1] == 2048 and x0 == 0, (res[0].data.shape, x0)
res = stage1.OneOverFStep(res, output_dir=od, method="median").run(nirspec_mask_width=16, save_results=False)
log("integration-level 1/f done")
if opt.get("badpix", "1") == "1":
    res = stage2.BadPixStep(res, baseline_ints=[60, -10], output_dir=od).run(
        space_thresh=float(opt.get("sthr", 15)), time_thresh=float(opt.get("tthr", 10)),
        box_size=int(opt.get("box", 5)), save_results=False)
    log("badpix done")
if opt.get("trace", "edge") == "edge":
    cens = stage2.TracingStep(res, deepframe=None, output_dir=od).run(save_results=False)
    if isinstance(cens, tuple):  # 2.1.x returns (centroids, order0mask, smoothed_lc)
        cens = cens[0]
    if isinstance(cens, str):
        cens = pd.read_csv(cens, comment="#")
    elif isinstance(cens, np.ndarray):
        cens = pd.DataFrame({"xpos": cens[0], "ypos": cens[1]})
    ypos = np.asarray(cens["ypos"])
else:
    ypos = np.load(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/round2/out/nom_{DET}.npz")["ypos"]
cube = np.concatenate([np.asarray(m.data, dtype=np.float64) for m in res])
xstart = 500 if DET == "nrs1" else 0  # G395H SUB2048 trace start, as both 2.1.0 and 2.3.0 use
flux = stage3.do_box_extraction(cube, np.ones_like(cube), ypos, width=float(opt.get("width", 8)),
                                extract_start=xstart, progress=False)[0]
tmp = f"{OUT}/.{NAME}_{DET}.npz"
np.savez(tmp, flux=flux, ypos=ypos, opts=OPTS, s1=S1)
os.replace(tmp, f"{OUT}/{NAME}_{DET}.npz")
os.rmdir(od) if not os.listdir(od) else None
log("saved", NAME, flux.shape)
