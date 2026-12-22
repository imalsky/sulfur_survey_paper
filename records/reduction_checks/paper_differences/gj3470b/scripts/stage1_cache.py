"""Stage 1 of one GJ 3470b F322W2 segment with Eureka! (production S1 ecf, paths changed; optionally another CRDS
context), then a cache for the Stage 3 arms: pre-flat rateints sci (float32, full frame), err and bad-pixel mask
(rows 0-89), the reference-pixel mask, the flat (2D, saved once per tag) and the times. The Stage 1 products are
deleted. Writes <cache>/<tag>/seg00N.npz atomically, then seg00N.done.

usage: stage1_cache.py TAG SEG     (TAG 'c1535' = our context; 'c1093' = CRDS context jwst_1093.pmap)
"""

import glob
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

ITEM = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3")
UNCAL = Path("/scratch/imalsky/parked_uncal/GJ3470b_F322W2/uncal")
PROD = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F322W2")
NROW = 90


def make_s1(tag: str, seg: int) -> Path:
    work = ITEM / "work" / f"{tag}_seg{seg:03d}"
    if work.exists():
        shutil.rmtree(work)
    (work / "uncal").mkdir(parents=True)
    src = UNCAL / f"jw01185016001_04103_00001-seg{seg:03d}_nrcalong_uncal.fits"
    os.symlink(src, work / "uncal" / src.name)
    lines = []
    for line in open(PROD / "ecf/nrcalong/s1/S1_gj3470b_f322w2_nrcalong.ecf"):
        key = line.split()[0] if line.split() else ""
        if key == "maximum_cores":
            line = "maximum_cores       '3'\n"
        elif key == "ncpu":
            line = "ncpu                3\n"
        elif key == "topdir":
            line = f"topdir              {work}/\n"
        elif key == "isplots_S1":
            line = "isplots_S1          0\n"
        lines.append(line)
    (work / "S1_item3.ecf").write_text("".join(lines))
    return work


def main() -> None:
    tag, seg = sys.argv[1], int(sys.argv[2])
    out = ITEM / "cache" / tag
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    work = make_s1(tag, seg)
    from eureka.S1_detector_processing.s1_process import EurekaS1Pipeline, rampfitJWST

    flat_override = None
    if tag == "c1093":
        # context jwst_1093.pmap's references for the steps where it differs from 1535 (logs/bestrefs.log); the rest
        # of 1535 stays (jwst 2.0.1 cannot run on the 1093 context itself: unknown reference types)
        R = ITEM / "crds1093/references/jwst/nircam"
        orig_run = EurekaS1Pipeline.run

        def run(self, *a, **k):
            self.dark_current.override_dark = str(R / "jwst_nircam_dark_0355.fits")
            self.superbias.override_superbias = str(R / "jwst_nircam_superbias_0141.fits")
            self.dq_init.override_mask = str(R / "jwst_nircam_mask_0063.fits")
            self.jump.override_readnoise = str(R / "jwst_nircam_readnoise_0157.fits")
            self.ramp_fit.override_readnoise = str(R / "jwst_nircam_readnoise_0157.fits")
            return orig_run(self, *a, **k)

        EurekaS1Pipeline.run = run
        flat_override = str(R / "jwst_nircam_flat_0603.fits")

    rampfitJWST("item3", ecf_path=str(work) + "/")
    ri = glob.glob(f"{work}/nrcalong/Stage1/**/*rateints.fits", recursive=True)
    assert len(ri) == 1, ri
    from jwst import datamodels
    from jwst.assign_wcs import AssignWcsStep
    from jwst.flatfield import FlatFieldStep

    with datamodels.open(ri[0]) as m:
        refs = {k: m.meta.ref_file.instance[k]["name"] for k in m.meta.ref_file.instance if "name" in m.meta.ref_file.instance[k]}
        sci = np.array(m.data, dtype=np.float32)
        err = np.array(m.err[:, :NROW], dtype=np.float32)
        dq = np.array(m.dq)
        tmid = np.array(m.int_times["int_mid_BJD_TDB"]) - 2400000.5
        m2 = FlatFieldStep.call(AssignWcsStep.call(m), **({"override_flat": flat_override} if flat_override else {}))
        flat_applied = np.array(m2.data, dtype=np.float64)
        flat_name = m2.meta.ref_file.flat.name
        errf = np.array(m2.err[:, :NROW], dtype=np.float32)
    with np.errstate(all="ignore"):
        flat = np.nanmedian(sci / flat_applied, axis=0).astype(np.float32)  # rateints / flat-fielded = flat
    del flat_applied
    print(f"{tag} seg {seg}: refs {refs} flat {flat_name}; S1+flat {time.time() - t0:.0f} s", flush=True)
    shutil.rmtree(work)
    bad = (dq[:, :NROW] & 1) > 0
    refmask = (dq[0] & (1 << 31)) > 0
    tmp = out / f"seg{seg:03d}.tmp.npz"
    np.savez(tmp, sci=sci, err=err, errf=errf, bad=bad, refmask=refmask, time=tmid, flat=flat)
    os.replace(tmp, out / f"seg{seg:03d}.npz")
    (out / f"seg{seg:03d}.done").write_text(f"{refs} {flat_name}\n")
    print(f"{tag} seg {seg}: cached in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
