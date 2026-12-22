"""exoTEDRF 2.3.0 Stage 2 + box extraction (width 8) for WASP-96b G395H 4082/1, one detector, in memory.

Steps (exoTEDRF 2.3.0 run_stage2 for NIRSpec): AssignWCS, Extract2D, SourceType, WaveCorr, [FlatField and Background
not run for NIRSpec], OneOverF (integration level, 'median', mask width 16), BadPix (space 15, time 10, baseline
ints BASE: not stated in the paper), PCAReconstruct (optional), Tracing (edgetrigger), then the width-8 box
extraction (stage3.box_extract_nirspec) on the final cube and, with the same centroids (stage3.do_box_extraction),
on the cube after each step (rate, after 1/f, after BadPix) so a window effect can be placed on a step.
usage: s2_exotedrf230.py DET S1VARIANT S2MASK PCA BASE OUTNAME
  S2MASK: none | dq (full-frame rateints DQ != 0, as RampFitStep's pixelflags) | dqart (dq | reset-artifact mask)
  PCA: none | ypos (remove the one component of 10 most correlated with the trace y position) | k (1-based index)
  BASE: e.g. 60,-10
writes round2/out/<OUTNAME>_<DET>.npz
"""
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
from jwst import datamodels

from exotedrf import stage1, stage2, stage3, utils

DET, S1V, S2MASK, PCAOPT, BASE, NAME = sys.argv[1:7]
BASE = [int(b) for b in BASE.split(",")]
IN = f"/scratch/imalsky/w96gap2/s1/{S1V}"
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/round2/out"
os.makedirs(OUT, exist_ok=True)
od = f"/scratch/imalsky/w96gap2/s2tmp_{DET}_{NAME}/"
os.makedirs(od, exist_ok=True)
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def cube_of(models):
    return np.concatenate([np.asarray(m.data, dtype=np.float64) for m in models])


files = sorted(glob.glob(f"{IN}/*_{DET}_rateints.fits"))
assert len(files) == 2, files
res = [datamodels.open(f) for f in files]
times = np.concatenate([np.asarray(m.int_times["int_mid_BJD_TDB"], dtype="<f8") for m in res]) - 2400000.5
masks = None
if S2MASK != "none":
    masks = []
    for m in res:
        fl = (m.dq != 0)
        if S2MASK == "dqart":
            fl = fl | utils.mask_reset_artifact(m).astype(bool)
        masks.append(fl.astype(int))
    log("full-frame masks, flagged pixels per segment", [int(x.sum()) for x in masks])
res = stage2.AssignWCSStep(res, output_dir=od).run(save_results=False)
res = stage2.Extract2DStep(res, output_dir=od).run(save_results=False)
res = stage2.SourceTypeStep(res, output_dir=od).run(save_results=False)
res = stage2.WaveCorrStep(res, output_dir=od).run(save_results=False)
xs0, ys0 = int(getattr(res[0], "xstart", 1) or 1) - 1, int(getattr(res[0], "ystart", 1) or 1) - 1
log("WCS steps done; frame", res[0].data.shape, type(res[0]).__name__, "xstart0", xs0, "ystart0", ys0)
stages = {"rate": cube_of(res)}
res = stage1.OneOverFStep(res, output_dir=od, pixel_masks=masks, method="median").run(
    nirspec_mask_width=16, save_results=False)
stages["oof"] = cube_of(res)
log("integration-level 1/f done")
res = stage2.BadPixStep(res, baseline_ints=BASE, output_dir=od).run(space_thresh=15, time_thresh=10,
                                                                     save_results=False)
stages["badpix"] = cube_of(res)
log("badpix done")
deepframe = None
pca_info = ""
if PCAOPT != "none":
    if PCAOPT == "ypos":
        # choose the component by its correlation with the per-integration trace y position (flux-weighted
        # centroid in the +-4 rows around the deep-frame peak), using exoTEDRF's own PCA (soss_stability_pca)
        cube = stages["badpix"]
        med = np.nanmedian(cube, 0)
        pk = np.nanargmax(med, 0)
        yy = np.arange(cube.shape[1])[:, None]
        w = np.abs(yy - pk[None]) <= 4
        sub = np.where(w[None], cube, 0)
        ycen = (sub * yy[None]).sum((1, 2)) / sub.sum((1, 2))
        comps = stage2.soss_stability_pca(cube, n_components=10)[0]
        r = [np.corrcoef(c, ycen)[0, 1] for c in comps]
        k = int(np.argmax(np.abs(r))) + 1
        pca_info = f"ypos component {k} (r {r[k - 1]:+.2f}; all {np.round(r, 2).tolist()})"
        log("PCA y-drift choice:", pca_info)
    else:
        k = int(PCAOPT)
    res, deepframe = stage2.PCAReconstructStep(res, baseline_ints=BASE, output_dir=od).run(
        save_results=False, pca_components=10, remove_components=[k])
    stages["pca"] = cube_of(res)
    log("PCA done, removed", k)
cens = stage2.TracingStep(res, deepframe=deepframe, output_dir=od).run(save_results=False)
if isinstance(cens, str):
    cens = pd.read_csv(cens, comment="#")
elif isinstance(cens, np.ndarray):
    cens = pd.DataFrame({"xpos": cens[0], "ypos": cens[1]})
log("tracing done")
wave, flux, ferr, w = stage3.box_extract_nirspec(res, cens, 8)
xstart = utils.get_nrs_trace_start(DET, utils.get_soss_subarray(res[0]), utils.get_nrs_grating(res[0]))
out = dict(flux=flux, ferr=ferr, wave=wave[0], time=times, xpos=np.asarray(cens["xpos"]),
           ypos=np.asarray(cens["ypos"]), xstart0=xs0, ystart0=ys0, pca_info=pca_info)
for k, c in stages.items():
    out[f"flux_{k}"] = stage3.do_box_extraction(c, np.ones_like(c), np.asarray(cens["ypos"]), width=8,
                                                extract_start=xstart, progress=False)[0]
np.savez(f"{OUT}/{NAME}_{DET}.npz", **out)
log("saved", f"{OUT}/{NAME}_{DET}.npz", flux.shape)
