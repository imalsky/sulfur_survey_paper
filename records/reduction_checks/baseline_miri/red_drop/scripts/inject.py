"""Injection into our WASP-39b MIRI LRS Stage 2 images (calints), then Eureka! Stage 3 with our control file.

mode null:   the calints unchanged (linked), the baseline for the differences.
mode smooth: the real transit deepened by delta(lambda) = 2000 + 300 (lambda - 9.5 um) ppm, no step.
mode step:   delta = 2000 ppm below 10.0 um and 1000 ppm from 10.0 um (a -1000 ppm step at row about 242).
The star in each pixel is (pixel - the row's background), the background being the mean of the columns more than 11
from the trace inside columns 11-60, as Eureka! Stage 3 takes it; every column 11-60 is scaled by 1 - delta s(t),
with s(t) the fixed-orbit transit shape (lcfit: orbit.json, LD 0.08/0.10) at unit depth. Flat field and photom
(skipped) are per-pixel factors, so injecting after Stage 2 equals injecting in the rateints.
Usage: inject.py MODE WORK_DIR   (writes WORK_DIR/inj_MODE/Stage2, runs Stage 3 into WORK_DIR/inj_MODE/Stage3)
"""

import glob
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import astropy.io.fits as fits
import batman

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lcfit import PAPER, U_FIXED, orbit  # noqa: E402

mode = sys.argv[1]
TOP = f"{sys.argv[2]}/inj_{mode}"
S2IN = glob.glob(f"{PAPER}/data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage2/S2_*")[0]
ECF = f"{PAPER}/data/inhouse_reductions/WASP-39b_MIRI_LRS/ecf/mirimage/s3/S3_wasp39b_miri_lrs_mirimage.ecf"
LABEL = "wasp39b_miri_lrs_mirimage"
XC, HW_BG, C0, C1 = 36, 11, 11, 61
DEPTH0 = 0.021


def delta(lam):
    """The injected depth change (fraction) at wavelength `lam` (um) for this mode."""
    if mode == "smooth":
        return (2000.0 + 300.0 * (lam - 9.5)) * 1e-6
    if mode == "step":
        return np.where(lam < 10.0, 2000.0, 1000.0) * 1e-6
    raise ValueError(mode)


os.makedirs(f"{TOP}/Stage2", exist_ok=True)
os.makedirs(f"{TOP}/ecf", exist_ok=True)
o = orbit("W39")
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc = o["t0"], o["per"], np.sqrt(DEPTH0), o["a"], o["inc"]
p.ecc, p.w, p.u, p.limb_dark = 0.0, 90.0, list(U_FIXED), "quadratic"
for fn in sorted(glob.glob(f"{S2IN}/*calints.fits")):
    dst = f"{TOP}/Stage2/{os.path.basename(fn)}"
    if mode == "null":
        if not os.path.exists(dst):
            os.symlink(fn, dst)
        continue
    with fits.open(fn) as hd:
        t = np.asarray(hd["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)  # native order: batman misreads >f8
        lam = hd["WAVELENGTH"].data[:, XC]
        sci = hd["SCI"].data.astype(np.float64)
        s = (1.0 - batman.TransitModel(p, t).light_curve(p)) / DEPTH0  # unit-depth transit shape
        cols = np.arange(72)
        bgcols = (cols >= C0) & (cols < C1) & (np.abs(cols - XC) > HW_BG)
        bg = np.nanmean(sci[:, :, bgcols], axis=2)  # (nint, nrow)
        dl = np.nan_to_num(delta(np.nan_to_num(lam, nan=0.0)))  # per row
        fac = dl[None, :] * s[:, None]  # (nint, nrow)
        new = sci.copy()
        new[:, :, C0:C1] = sci[:, :, C0:C1] - fac[:, :, None] * (sci[:, :, C0:C1] - bg[:, :, None])
        hd["SCI"].data = new.astype(np.float32)
        hd.writeto(dst, overwrite=True)
    print("wrote", dst, "max injected fraction", float(fac.max()), flush=True)

# control file: ours, with this folder's paths, 4 CPUs and no figures
lines = []
for ln in open(ECF):
    key = ln.split()[0] if ln.strip() and not ln.startswith("#") else None
    if key == "ncpu":
        ln = "ncpu                4\n"
    elif key == "isplots_S3":
        ln = "isplots_S3          0\n"
    elif key == "topdir":
        ln = f"topdir              {TOP}/\n"
    elif key == "inputdir":
        ln = "inputdir            Stage2/\n"
    elif key == "outputdir":
        ln = "outputdir           Stage3/\n"
    lines.append(ln)
open(f"{TOP}/ecf/S3_{LABEL}.ecf", "w").writelines(lines)
if os.path.isdir(f"{TOP}/Stage3"):
    shutil.rmtree(f"{TOP}/Stage3")
import eureka.S3_data_reduction.s3_reduce as s3  # noqa: E402

s3.reduce(LABEL, ecf_path=f"{TOP}/ecf/")
open(f"{TOP}/DONE", "w").write("ok\n")
