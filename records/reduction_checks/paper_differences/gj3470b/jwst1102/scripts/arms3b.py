"""More readings of the Pegasus background (beatty.txt:1089-1104) and noise-attribution arms, on one cached segment.

  PU0     "two-dimensional, second-order spline ... median-box size of 20 pixels" read as photutils Background2D per
          amplifier: box 20, median estimator, 3x3 mesh median filter, BkgZoomInterpolator(order=order), rows 5-75 and
          130-140 and reference pixels masked, after the single global 3-sigma clip; no flat; row step; opt hw 9
  PUb     PU0 + reference-pixel re-run reading b (arms3.refpix)
  PU0_hw5 PU0 with aperture 5
  PS_norow  spline background (arms3 bgP global) without the row step (noise attribution)
  Arow_nf   production background + row step, no flat
  ctrl      as arms3 (pairing control)
usage: arms3b.py TAG SEG
"""

import sys
import warnings
from pathlib import Path

import numpy as np
from photutils.background import Background2D, BkgZoomInterpolator, MedianBackground

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e/scripts")
import arms3 as A  # noqa: E402

warnings.filterwarnings("ignore")
ITEM = A.ITEM
NROW = A.NROW


def bg_photutils(full, refmask, filt=3, order=2):
    y = np.arange(256)
    rowmask = ((y >= 5) & (y <= 75)) | ((y >= 130) & (y <= 140))
    model = np.empty((len(full), NROW, 2048))
    for i, f in enumerate(full):
        use = np.isfinite(f) & ~refmask & ~rowmask[:, None]
        v = f[use]
        use &= np.abs(f - np.median(v)) < 3 * np.std(v)
        for a in range(4):
            sl = slice(512 * a, 512 * a + 512)
            b = Background2D(np.where(use[:, sl], f[:, sl], 0.0), 20, mask=~use[:, sl], filter_size=filt,
                             bkg_estimator=MedianBackground(), interpolator=BkgZoomInterpolator(order=order))
            model[i, :, sl] = b.background[:NROW]
    return model


def main():
    tag, seg = sys.argv[1], int(sys.argv[2])
    z = np.load(ITEM / "cache" / tag / f"seg{seg:03d}.npz")
    sci, err, errf, bad, refmask, flat = z["sci"], z["err"], z["errf"], z["bad"], z["refmask"], z["flat"]
    yr = np.round(np.load(A.TRACE)).astype(int)
    sci = np.where(np.concatenate([bad, np.zeros((len(bad), 256 - NROW, 2048), bool)], axis=1), np.nan, sci).astype(np.float64)
    sci[:, refmask] = 0.0
    with np.errstate(all="ignore"):
        scif = sci / np.where(refmask, 1.0, flat)[None]
    sub = sci[:, :NROW]
    med = np.nanmedian(sub, axis=0)
    mad = 1.4826 * np.nanmedian(np.abs(sub - med[None]), axis=0)
    badA = bad | (np.abs(sub - med[None]) > 7 * np.maximum(mad, 1e-9)[None])
    del sub
    out = {"time": z["time"]}

    def save(name, f90, e, hw=9, only=None):
        box, boxe, opt, opte = A.extract(f90, e, badA, yr, hw, "med")
        if only != "opt":
            out[f"{name}_box"], out[f"{name}_boxe"] = box, boxe
        if only != "box":
            out[f"{name}_opt"], out[f"{name}_opte"] = opt, opte

    fF = scif[:, :NROW]
    save("ctrl", fF - A.bg_A(fF, yr, 14), errf)
    fN = sci[:, :NROW]
    rr = A.row_sub(fN.copy(), 2044)
    save("Arow_nf", rr - A.bg_A(rr, yr, 14), err, only="opt")
    mdl = A.bg_P(sci, refmask, "global", "spline")
    save("PS_norow", sci[:, :NROW] - mdl, err, only="opt")
    del mdl
    mdl = bg_photutils(sci, refmask)
    base = sci[:, :NROW] - mdl
    p0 = A.row_sub(base.copy(), 2044)
    save("PU0", p0, err, only="opt")
    save("PU0_hw5", p0, err, hw=5, only="opt")
    save("PUb", A.row_sub(A.refpix(base.copy(), refmask), 2044), err, only="opt")
    dest = ITEM / "spectra" / f"{tag}_b"
    dest.mkdir(parents=True, exist_ok=True)
    tmp = dest / f"seg{seg:03d}.tmp.npz"
    np.savez_compressed(tmp, **out)
    tmp.rename(dest / f"seg{seg:03d}.npz")
    print(f"{tag} seg {seg}: arms {sorted(k for k in out if k.endswith(('_box', '_opt')))}", flush=True)


if __name__ == "__main__":
    main()
