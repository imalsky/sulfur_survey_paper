"""Stage 1 (our S1.ecf settings) + flat reference for one uncal; saves mean rate and error (DN/s), DQ, wavelength, flat.

The first group is dropped, as in the visits' Stage 1.

usage: red.py NAME...   (env LOCAL=folder: read there and keep the file; otherwise download to dl/ and delete)
"""
import os
import sys
import time
from pathlib import Path

W = Path("/home/imalsky/tmp/miri_sky_check")
os.environ.update(CRDS_PATH="/scratch/imalsky/crds_cache", CRDS_SERVER_URL="https://jwst-crds.stsci.edu", CRDS_CONTEXT="jwst_1535.pmap")
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import warnings

import numpy as np

warnings.filterwarnings("ignore")
from astroquery.mast import Observations
from jwst.assign_wcs import AssignWcsStep
from jwst.flatfield import FlatFieldStep
from jwst.pipeline.calwebb_detector1 import Detector1Pipeline
from jwst.srctype import SourceTypeStep
from stdatamodels.jwst import datamodels

Observations.TIMEOUT = 300


def reduce(path):
    p = Detector1Pipeline()
    for k in ("ipc", "rscd", "emicorr", "clean_flicker_noise"):
        getattr(p, k).skip = True
    for k in ("group_scale", "dq_init", "saturation", "firstframe", "lastframe", "reset", "refpix", "linearity", "dark_current",
              "gain_scale", "jump", "ramp_fit"):
        getattr(p, k).skip = False
    p.jump.rejection_threshold = 7.0
    p.jump.minimum_sigclip_groups = 100
    p.ramp_fit.algorithm = "OLS_C"
    got = {}

    def grab(model, suffix=None, **kw):
        if suffix == "rateints":
            got["ri"] = model.copy()

    p.save_model = grab
    p.process(str(path))
    return got["ri"]


for name in sys.argv[1:]:
    o = W / "out_first_dropped" / (name + ".npz")
    if o.exists():
        continue
    ext = os.environ.get("LOCAL")
    f = (Path(ext) if ext else W / "dl") / (name + "_mirimage_uncal.fits")
    if not ext and not f.exists():
        for a in range(4):
            try:
                if Observations.download_file(f"mast:JWST/product/{f.name}", local_path=str(f), cache=False)[0] == "COMPLETE":
                    break
            except Exception as e:
                print("retry", name, e)
    t = time.time()
    ri = reduce(f)
    w = SourceTypeStep.call(AssignWcsStep.call(ri))
    ff = FlatFieldStep.call(w)
    fl = Path(ff.meta.ref_file.flat.name).name
    with datamodels.open("/scratch/imalsky/crds_cache/references/jwst/miri/" + fl) as F:
        flat = np.array(F.data)
    d = np.array(ri.data, float)
    q = np.array(ri.dq)
    d[(q & 1) > 0] = np.nan
    yy, xx = np.indices(d.shape[1:])
    wl = w.meta.wcs(xx, yy)[2]
    med = np.nanmedian(d, 0)
    s = 1.4826 * np.nanmedian(abs(d - med), 0)
    dc = np.where(abs(d - med) > 5 * np.maximum(s, 1e-9), np.nan, d)
    n = np.isfinite(dc).sum(0)
    refs = {k: getattr(ri.meta.ref_file, k).name for k in ("dark", "linearity", "gain", "reset", "saturation", "readnoise")}
    np.savez_compressed(
        o, mean=np.nanmean(dc, 0), err=np.nanstd(dc, 0, ddof=1) / np.sqrt(np.maximum(n, 1)), n=n,
        dq=np.bitwise_and.reduce(q, 0), flat=flat, wl=wl, perr=np.nanmedian(np.array(ri.err, float), 0),
        vr=np.nanmedian(np.array(ri.var_rnoise, float), 0), ngroups=ri.meta.exposure.ngroups,
        nints=ri.meta.exposure.nints, t0=ri.meta.exposure.start_time, refs=str(refs) + fl,
        cube=d.astype("f4"))
    if not ext:
        f.unlink()
    print("DONE", name, d.shape, refs, fl, round(time.time() - t), "s", flush=True)
