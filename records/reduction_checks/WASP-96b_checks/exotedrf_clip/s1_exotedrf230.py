"""exoTEDRF 2.3.0 Stage 1 for WASP-96b G395H 4082/1, one detector, in memory (no intermediate files).

Steps and order are exoTEDRF 2.3.0 run_stage1 for NIRSpec: DQInit, Saturation, SuperBias (custom: median of group 0
over all integrations, 'constant'), [RefPix not run for NIRSpec], DarkCurrent, OneOverF (group level, 'median',
nirspec_mask_width 16, centroids from the deep stack), Linearity, Jump (time domain only, threshold 10, window 5,
flag_up_ramp False), RampFit, GainScale. exoTEDRF's own classes/functions are called with save_results=False, except:
  - the custom superbias frame is built here from the uncal files (exoTEDRF's make_custom_superbias reads files;
    group 0 is unchanged by DQInit and Saturation, so the frame is the same);
  - RampFit calls the same jwst step as exoTEDRF but with maximum_cores='1' instead of 'quarter' (per-pixel OLS,
    result independent of cores), then exoTEDRF's cosmetic nearest-neighbour NaN fill.
Variants (after DarkCurrent, from one shared copy):
  nominal   pixel_masks=None in the 1/f step (exoTEDRF 2.3.0 default)
  artmask   pixel_masks = utils.mask_reset_artifact(segment) in the 1/f step (control)
  nojump    as nominal, JumpStep skipped
Also saves, per variant, the JUMP-flag count per integration inside rows ypos+-4 (rough trace from the last group).
usage: s1_exotedrf230.py DET VARIANT[,VARIANT]   writes /scratch/imalsky/w96gap2/s1/<variant>/<root>_<det>_rateints.fits
"""
import copy
import glob
import os
import sys
import time

import bottleneck as bn
import numpy as np
from astropy.io import fits
from scipy.interpolate import griddata

from jwst.pipeline import calwebb_detector1
from exotedrf import stage1, utils

DET = sys.argv[1]
VARIANTS = sys.argv[2].split(",")
RAW = "/scratch/imalsky/w96gap2/uncal"
OUT = "/scratch/imalsky/w96gap2/s1"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


files = sorted(glob.glob(f"{RAW}/*_{DET}_uncal.fits"))
assert len(files) == 2, files
od = f"{OUT}/tmp_{DET}/"
os.makedirs(od, exist_ok=True)

res = stage1.DQInitStep(files, output_dir=od).run(save_results=False)
log("DQInit done")
res = stage1.SaturationStep(res, output_dir=od).run(save_results=False)
log("Saturation done")
g0 = np.concatenate([fits.getdata(f)[:, 0] for f in files])
superbias = bn.nanmedian(g0, axis=0)
del g0
res = [stage1.subtract_custom_superbias(s, superbias, method="constant", save_results=False)[0] for s in res]
log("custom superbias done, dtype", res[0].data.dtype)
res = stage1.DarkCurrentStep(res, output_dir=od).run(save_results=False)
log("Dark done")
base = [copy.deepcopy(s) for s in res] if len(VARIANTS) > 1 else res
del res

for k, var in enumerate(VARIANTS):
    segs = base if k == len(VARIANTS) - 1 else [copy.deepcopy(s) for s in base]
    if var == "nominal":
        masks = None
    elif var in ("nojump",):
        masks = None
    elif var == "artmask":
        masks = [utils.mask_reset_artifact(s) for s in segs]
        log("artifact pixels masked per segment", [int(m.sum()) for m in masks])
    else:
        raise ValueError(var)
    r = stage1.OneOverFStep(segs, output_dir=od, pixel_masks=masks, method="median").run(
        nirspec_mask_width=16, save_results=False)
    log(var, "group-level 1/f done")
    r = stage1.LinearityStep(r, output_dir=od).run(save_results=False)
    log(var, "linearity done")
    if var != "nojump":
        r = stage1.JumpStep(r, output_dir=od).run(save_results=False, flag_up_ramp=False, flag_in_time=True,
                                                  time_rejection_threshold=10, time_window=5)
        log(var, "time-domain jump done")
        last = np.concatenate([s.data[:, -1] for s in r])
        med = np.nanmedian(last, 0)
        pk = np.nanargmax(np.where(np.isfinite(med), med, -np.inf), 0)
        box = np.abs(np.arange(med.shape[0])[:, None] - pk[None]) <= 4
        jb = np.concatenate([((s.groupdq & 4) > 0).any(1) for s in r])
        np.savez(f"{OUT}/jumpcount_{DET}_{var}.npz", inbox=(jb & box[None]).sum((1, 2)), all=jb.sum((1, 2)), peakrow=pk)
        del last, jb
    os.makedirs(f"{OUT}/{var}", exist_ok=True)
    for f, s in zip(files, r):
        ri = calwebb_detector1.ramp_fit_step.RampFitStep().call(s, save_results=False, maximum_cores="1")[1]
        nint, dimy, dimx = ri.data.shape
        px, py = np.meshgrid(np.arange(dimx), np.arange(dimy))
        for j in range(nint):
            ii = np.where(np.isfinite(ri.data[j]))
            ri.data[j] = griddata(ii, ri.data[j][ii], (py, px), method="nearest")
        ri = calwebb_detector1.gain_scale_step.GainScaleStep().call(ri, save_results=False)
        name = os.path.basename(f).replace("_uncal.fits", "_rateints.fits")
        ri.save(f"{OUT}/{var}/{name}")
        log(var, "saved", name)
        del ri
    del r, segs
log("all done")
