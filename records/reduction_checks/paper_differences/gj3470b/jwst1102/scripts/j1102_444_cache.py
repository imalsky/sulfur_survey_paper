"""F444W (visit 1185/17) with the references of context 1535 forced by override (dark 0444, mask 0076, readnoise 0227,
superbias 0210, flat 0761; gain, linearity, saturation are the same in 1093 and 1535), so that the pair with item3's
f444w arms (Eureka! Stage 1 on jwst 2.0.1, context 1535) isolates the jwst code. Otherwise as below.

Stage 1 of one GJ 3470b F322W2 segment with jwst 1.10.2 (Beatty et al. 2024's stated version for Pegasus,
beatty.txt:1086-1088) and CRDS context jwst_1093.pmap (their stated context for the Eureka! run on the same jwst and
CRDS client, beatty.txt:1134-1136; the Pegasus context is not stated). calwebb_detector1 with its defaults except the
jump threshold 6 (ours; Pegasus' is not stated) and single-core jump/ramp fit. Then the same cache as item3's
stage1_cache.py (pre-flat rateints sci, err, flat-fielded err, bad mask rows 0-89, reference mask, flat, times),
plus the step status and reference-file names from the header. The rateints is deleted after reading.

usage: j1102_cache.py SEG
"""

import glob
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

E2E = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e")
UNCAL = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F444W/uncal")
R = "/scratch/imalsky/crds_cache/references/jwst/nircam/"
NROW = 90
TAG = "j1102_444"


def main() -> None:
    seg = int(sys.argv[1])
    out = E2E / "cache" / TAG
    out.mkdir(parents=True, exist_ok=True)
    work = E2E / "work" / f"{TAG}_seg{seg:03d}"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    t0 = time.time()
    import jwst
    from jwst import datamodels
    from jwst.assign_wcs import AssignWcsStep
    from jwst.flatfield import FlatFieldStep
    from jwst.pipeline import Detector1Pipeline

    assert jwst.__version__ == "1.10.2", jwst.__version__
    raw = UNCAL / f"jw01185017001_04103_00001-seg{seg:03d}_nrcalong_uncal.fits"
    # stdatamodels 1.3.1 (pinned by jwst 1.10.2) cannot read the ASDF extension of these 2026 MAST files ("Resolved to
    # relative URL"); a copy without that extension is read from the FITS keywords and tables, data unchanged
    from astropy.io import fits

    src = work / raw.name
    with fits.open(raw) as h:
        fits.HDUList([x for x in h if x.name != "ASDF"]).writeto(src)
    Detector1Pipeline.call(str(src), output_dir=str(work), save_results=True,
                           steps={"jump": {"rejection_threshold": 6.0, "maximum_cores": "none", "override_readnoise": R + "jwst_nircam_readnoise_0227.fits"},
                                  "ramp_fit": {"maximum_cores": "none", "override_readnoise": R + "jwst_nircam_readnoise_0227.fits"},
                                  "dark_current": {"override_dark": R + "jwst_nircam_dark_0444.fits"},
                                  "superbias": {"override_superbias": R + "jwst_nircam_superbias_0210.fits"},
                                  "dq_init": {"override_mask": R + "jwst_nircam_mask_0076.fits"}})
    ri = glob.glob(f"{work}/*rateints.fits")
    assert len(ri) == 1, ri
    with datamodels.open(ri[0]) as m:
        refs = {k: m.meta.ref_file.instance[k]["name"] for k in m.meta.ref_file.instance if "name" in m.meta.ref_file.instance[k]}
        steps = {k: v for k, v in m.meta.cal_step.instance.items()}
        ctx = m.meta.ref_file.crds.context_used
        calver = m.meta.calibration_software_version
        sci = np.array(m.data, dtype=np.float32)
        err = np.array(m.err[:, :NROW], dtype=np.float32)
        dq = np.array(m.dq)
        tmid = np.array(m.int_times["int_mid_BJD_TDB"]) - 2400000.5
        m2 = FlatFieldStep.call(AssignWcsStep.call(m), override_flat=R + "jwst_nircam_flat_0761.fits")
        flat_applied = np.array(m2.data, dtype=np.float64)
        flat_name = m2.meta.ref_file.flat.name
        errf = np.array(m2.err[:, :NROW], dtype=np.float32)
    with np.errstate(all="ignore"):
        flat = np.nanmedian(sci / flat_applied, axis=0).astype(np.float32)
    del flat_applied
    refmask = (dq[0] & (1 << 31)) > 0
    refrows = sci[:, :4, 4:2044]
    info = {"seg": seg, "cal_ver": calver, "context": ctx, "refs": refs, "flat": flat_name, "steps": steps,
            "nint": int(len(sci)), "ref_rows_finite": float(np.isfinite(refrows).mean()),
            "ref_rows_zero": float((refrows == 0).mean()), "ref_rows_mean": float(np.nanmean(refrows)) if np.isfinite(refrows).any() else None,
            "ref_rows_std": float(np.nanstd(refrows)) if np.isfinite(refrows).any() else None,
            "refmask_rows": [int(r) for r in np.where(refmask[:, 600])[0]], "s1_seconds": round(time.time() - t0)}
    print(json.dumps(info), flush=True)
    shutil.rmtree(work)
    bad = (dq[:, :NROW] & 1) > 0
    tmp = out / f"seg{seg:03d}.tmp.npz"
    np.savez(tmp, sci=sci, err=err, errf=errf, bad=bad, refmask=refmask, time=tmid, flat=flat)
    os.replace(tmp, out / f"seg{seg:03d}.npz")
    (out / f"seg{seg:03d}.done").write_text(json.dumps(info) + "\n")


if __name__ == "__main__":
    main()
