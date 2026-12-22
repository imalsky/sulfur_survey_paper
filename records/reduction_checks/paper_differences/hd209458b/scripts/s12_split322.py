"""HD 209458b F322W2: Eureka! Stages 1-2 one segment at a time from the production control files, with one change.

Each segment's calints keep SCI, ERR, DQ, VAR_RNOISE, WAVELENGTH, INT_TIMES (all Eureka! NIRCam Stage 3 reads);
VAR_POISSON and VAR_FLAT are dropped and DQ compressed to fit the disk. Stage 1-2 folders of a segment are deleted after it.
Each segment is cut into NPART files of consecutive integrations (jwst datamodels; INTSTART/INTEND and
INT_TIMES updated) to keep Stage 1 under the memory cap; at jump threshold 6 the cut does not change the flagged
hits (errors_found.md item 8). S1 changes: env S1SET="key=value;key=value". Copy of scratch/stage_reruns/hd209/s12_seg.py (work dir, 25 GB floor).
usage: s12_seg.py VARIANT GLBS(0/1) NCORES OUTDIR SEG [SEG ...]
"""
import glob
import os
import re
import shutil
import sys
import time

from astropy.io import fits

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
T = f"{P}/data/inhouse_reductions/HD209458b_F322W2"
WORK = f"{P}/scratch/overnight/item2/work322"
DROP = ("VAR_POISSON", "VAR_FLAT")


def setkey(text, key, value):
    new, n = re.subn(rf"(?m)^{key}\s+.*$", f"{key} {value}", text)
    if n != 1:
        raise ValueError(f"{key}: {n} lines")
    return new


def split(path, outdir, npart):
    from jwst import datamodels
    import numpy as np
    m = datamodels.open(path)
    n = m.data.shape[0]
    s0 = m.meta.exposure.integration_start
    edges = np.linspace(0, n, npart + 1).astype(int)
    base = os.path.basename(path).replace("_nrcalong_uncal.fits", "")
    for k in range(npart):
        a, b = edges[k], edges[k + 1]
        p = m.copy()
        p.data = m.data[a:b].copy()
        if p.int_times is not None and len(m.int_times):
            p.int_times = m.int_times[a:b].copy()
        if m.hasattr("zeroframe") and m.zeroframe is not None and m.zeroframe.shape[0] == n:
            p.zeroframe = m.zeroframe[a:b].copy()  # this exposure carries a ZEROFRAME, one per integration
        p.meta.exposure.integration_start = s0 + a
        p.meta.exposure.integration_end = s0 + b - 1
        p.meta.filename = f"{base}p{k + 1}_nrcalong_uncal.fits"
        p.save(f"{outdir}{base}p{k + 1}_nrcalong_uncal.fits")
        p.close()
    m.close()


def main():
    variant, glbs, ncores, outdir = sys.argv[1], sys.argv[2] == "1", int(sys.argv[3]), sys.argv[4]
    segs = sys.argv[5:]
    from eureka.S1_detector_processing.s1_process import rampfitJWST
    from eureka.S2_calibrations.s2_calibrate import calibrateJWST

    s1 = open(glob.glob(f"{T}/ecf/nrcalong/s1/S1_*.ecf")[0]).read()
    s2 = open(glob.glob(f"{T}/ecf/nrcalong/s2/S2_*.ecf")[0]).read()
    os.makedirs(outdir, exist_ok=True)
    for seg in segs:
        t0 = time.time()
        free = int(os.popen("quota -w | awk '/sda1/{print $3-$2}'").read().split()[0]) / 1e6
        if free < 25:
            raise SystemExit(f"home quota free {free:.1f} GB < 25 GB: stopping before seg {seg}")
        uncal = glob.glob(f"{T}/uncal/*-seg{seg}_nrcalong_uncal.fits")
        if len(uncal) != 1:
            raise FileNotFoundError(seg)
        top = f"{WORK}/{variant}/seg{seg}/"
        if os.path.exists(top):
            shutil.rmtree(top)
        os.makedirs(f"{top}uncal")
        split(uncal[0], f"{top}uncal/", int(os.environ.get("NPART", "3")))
        ecf1 = f"{top}ecf1/"
        os.makedirs(ecf1)
        t = setkey(s1, "topdir", top)
        t = setkey(t, "inputdir", "uncal/")
        t = setkey(t, "outputdir", "Stage1/")
        t = setkey(t, "maximum_cores", f"'{ncores}'")
        t = setkey(t, "ncpu", str(ncores))
        if glbs:
            # Trace at full-frame row 33 (production Stage 3 centroid 28 + ywindow start 5; SPARTA in Xue et al.
            # 2024 also 33). Rows 20-46 (trace +-13, Xue's Stage 3 background edge) are left out of the background.
            t = setkey(t, "grouplevel_bg", "True")
            t = setkey(t, "bg_y1", "20")
            t = setkey(t, "bg_y2", "47")
        for kv in [x for x in os.environ.get("S1SET", "").split(";") if x]:
            k, v = kv.split("=", 1)
            t = setkey(t, k, v)
        open(f"{ecf1}S1_hd209.ecf", "w").write(t)
        rampfitJWST("hd209", ecf_path=ecf1)
        s1out = glob.glob(f"{top}Stage1/S1_*")
        ecf2 = f"{top}ecf2/"
        os.makedirs(ecf2)
        t = setkey(s2, "topdir", top)
        t = setkey(t, "inputdir", os.path.relpath(s1out[0], top) + "/")
        t = setkey(t, "outputdir", "Stage2/")
        open(f"{ecf2}S2_hd209.ecf", "w").write(t)
        calibrateJWST("hd209", ecf_path=ecf2)
        shutil.rmtree(s1out[0])
        cal = glob.glob(f"{top}Stage2/S2_*/*calints.fits")
        if len(cal) != int(os.environ.get("NPART", "3")):
            raise RuntimeError(f"seg {seg}: {cal}")
        for c in cal:
            with fits.open(c) as h:
                # DQ is stored tile-compressed (GZIP, lossless for integers); Eureka! reads it through astropy unchanged.
                keep = fits.HDUList([fits.CompImageHDU(x.data, x.header, name="DQ", compression_type="GZIP_1")
                                     if x.name == "DQ" else x for x in h if x.name not in DROP])
                keep.writeto(f"{outdir}/{os.path.basename(c)}", overwrite=True)
        shutil.rmtree(top)
        print(f"SEGDONE {variant} seg{seg} {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
