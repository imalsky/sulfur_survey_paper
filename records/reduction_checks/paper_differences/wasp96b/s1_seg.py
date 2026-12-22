"""exoTEDRF Stage 1 on ONE segment (seg001: integrations 1-76, which hold window A), in memory, for whichever
exoTEDRF the interpreter has (2.3.0 with jwst 1.17.1, or 2.1.0 with jwst 1.12.5), in its run_stage1 order for
NIRSpec: DQInit, Saturation, SuperBias (custom constant: the median of group 0 over all 152 integrations of both
segments, precomputed by superbias.py, as utils.make_custom_superbias), [RefPix: run by 2.1.0 for NIRSpec, not by
2.3.0], DarkCurrent, OneOverF (group level, median, mask 16), Linearity, Jump, RampFit (maximum_cores '1'; per-pixel
fit, so the same as 'quarter'), cosmetic NaN fill, GainScale.
Options (comma list key=value):
  refpix=auto|0|1        auto: 1 under exoTEDRF < 2.2, else 0
  oofmask=none|art       1/f pixel mask: none, or utils.mask_reset_artifact (as 2.5.0 does)
  jump=time|ramp|both|none
  tthr=<float>           time-domain threshold (default 10)
  rthr=<float>           up-the-ramp threshold (default 15, exoTEDRF's run_stage1 default)
Writes /scratch/imalsky/w96on/s1/<NAME>/<root>_<det>_rateints.fits and <NAME>_<det>_jumps.npz (per-pixel count of
JUMP-flagged groups, uint8, nint x 32 x 2048).
usage: s1_seg.py DET NAME OPTIONS
"""
import glob
import os
import sys
import time

import numpy as np
from scipy.interpolate import griddata

import exotedrf
from exotedrf import stage1, utils
from jwst.pipeline import calwebb_detector1

DET, NAME, OPTS = sys.argv[1], sys.argv[2], sys.argv[3]
opt = dict(kv.split("=") for kv in OPTS.split(",")) if OPTS else {}
VER = getattr(exotedrf, "__version__", None)
if VER is None:
    from importlib.metadata import version
    VER = version("exotedrf")
major_minor = tuple(int(v) for v in VER.split(".")[:2])
refpix = opt.get("refpix", "auto")
refpix = (major_minor < (2, 2)) if refpix == "auto" else refpix in ("1", "jwst")
RAW = "/scratch/imalsky/w96on/uncal"
OUT = f"/scratch/imalsky/w96on/s1/{NAME}"
os.makedirs(OUT, exist_ok=True)
od = f"/scratch/imalsky/w96on/tmp_{DET}_{NAME}/"
os.makedirs(od, exist_ok=True)
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


log("exoTEDRF", VER, "options", opt, "refpix", refpix)
f = sorted(glob.glob(f"{RAW}/*seg001_{DET}_uncal.fits"))
assert len(f) == 1, f
superbias = np.load(f"/scratch/imalsky/w96on/superbias_{DET}.npy")
res = stage1.DQInitStep(f, output_dir=od).run(save_results=False)
res = stage1.SaturationStep(res, output_dir=od).run(save_results=False)
res = [stage1.subtract_custom_superbias(s, superbias, method="constant", save_results=False)[0] for s in res]
log("DQInit, Saturation, custom superbias done")
if opt.get("refpix") == "jwst":
    # jwst's RefPixStep at its defaults, as exoTEDRF 2.1.x runs it for NIRSpec (2.1.0 stage1.py:430-432);
    # 2.3.0's RefPixStep skips NIRSpec.
    res = [calwebb_detector1.refpix_step.RefPixStep().call(s, save_results=False) for s in res]
    log("jwst RefPix done")
elif refpix:
    res = stage1.RefPixStep(res, output_dir=od).run(save_results=False)
    log("RefPix done")
res = stage1.DarkCurrentStep(res, output_dir=od).run(save_results=False)
masks = None
if opt.get("oofmask", "none") == "art":
    masks = [utils.mask_reset_artifact(s) for s in res]
res = stage1.OneOverFStep(res, output_dir=od, pixel_masks=masks, method="median").run(
    nirspec_mask_width=16, save_results=False)
log("1/f done")
res = stage1.LinearityStep(res, output_dir=od).run(save_results=False)
log("linearity done")
jm = opt.get("jump", "time")
if "detname" in opt:
    # exoTEDRF 2.1.x jumpstep_in_time compares utils.get_detector_name (lower case) with 'NRS1' (2.1.0
    # stage1.py:1483-1489): detname=upper fixes the comparison, detname=NRS1 makes every detector take NRS1's 62.
    _orig_det = utils.get_detector_name
    utils.get_detector_name = ((lambda d: _orig_det(d).upper()) if opt["detname"] == "upper"
                               else (lambda d, _v=opt["detname"]: _v))
    log("get_detector_name patched:", opt["detname"])
if "artmx" in opt:
    # The time-domain jump step's reset-artifact mask (stage1.py:1695, utils.mask_reset_artifact): artmx=0 drops it,
    # artmx=<n> places it as for max_reset_int n (2.1.x gives NRS1 58 instead of 62: its lower-case detector name).
    def _art(datafile, _mx=int(opt["artmx"])):
        nints, dimy, dimx = datafile.data.shape[0], datafile.data.shape[-2], datafile.data.shape[-1]
        a = np.zeros((nints, dimy, dimx), int)
        i0 = datafile.meta.exposure.integration_start
        i1 = min(datafile.meta.exposure.integration_end, _mx)
        if _mx > 0 and i0 < _mx:
            for j, jj in enumerate(range(i0, i1)):
                a[j, max(_mx - (jj + 2), 0):min(_mx - jj, dimy), :] = 1
        return a
    utils.mask_reset_artifact = _art
    log("time-domain jump artifact mask: max_reset_int", opt["artmx"])
if jm in ("ramp", "both"):
    # exoTEDRF's JumpStep runs jwst's with maximum_cores='quarter' (32 workers on this machine, ~320 GB): the same
    # call (stage1.py:1343-1347, minimum_sigclip_groups 1e6 keeps it up-the-ramp) on one core, then the time-domain
    # step for 'both' (stage1.py:1353-1355).
    res = [calwebb_detector1.jump_step.JumpStep().call(
        s, save_results=False, rejection_threshold=float(opt.get("rthr", 15)), maximum_cores="1",
        minimum_sigclip_groups=int(1e6)) for s in res]
    if jm == "both":
        res = [stage1.jumpstep_in_time(s, window=5, thresh=float(opt.get("tthr", 10)), fileroot="x",
                                       save_results=False, output_dir=od) for s in res]
    log("jump done", jm)
elif jm == "time":
    res = stage1.JumpStep(res, output_dir=od).run(
        save_results=False, flag_up_ramp=(jm in ("ramp", "both")), flag_in_time=(jm in ("time", "both")),
        rejection_threshold=float(opt.get("rthr", 15)), time_rejection_threshold=float(opt.get("tthr", 10)))
    log("jump done", jm)
s = res[0]
jumps = ((s.groupdq & 4) > 0).sum(1).astype(np.uint8)
np.savez(f"{OUT}/{NAME}_{DET}_jumps.npz", jumps=jumps)
ri = calwebb_detector1.ramp_fit_step.RampFitStep().call(s, save_results=False, maximum_cores=("none" if major_minor < (2, 2) else "1"))[1]
nint, dimy, dimx = ri.data.shape
px, py = np.meshgrid(np.arange(dimx), np.arange(dimy))
for j in range(nint):
    ii = np.where(np.isfinite(ri.data[j]))
    ri.data[j] = griddata(ii, ri.data[j][ii], (py, px), method="nearest")
ri = calwebb_detector1.gain_scale_step.GainScaleStep().call(ri, save_results=False)
name = os.path.basename(f[0]).replace("_uncal.fits", "_rateints.fits")
ri.save(f"{OUT}/{name}")
os.rmdir(od) if not os.listdir(od) else None
log("saved", name)
