"""F444W arms (prediction test of the F322W2 background result) on one cached segment. Production F444W: xwindow
738-2000, bg_hw 15, spec_hw 5 (ecf/nrcalong/s3). Pegasus as stated for F444W (beatty.txt:1089-1117): rows 5-75
masked (rows 130-140 only in F322W2), photutils / spline background per amplifier, row step from columns up to 600
(here 4-600, the reference columns 0-3 left out).
  ctrl       flat, production background (hw 15), box/opt hw 5
  E4         their Eureka! S3 (bg_hw 13, spec_hw 5 in their ecf; the paper says 4: beatty.txt:1157) -> hw 4
  PU0        no flat, photutils background (arms3b reading), row step, opt hw 5
  PU0_hw9    same, opt hw 9
  PU_norow   photutils background alone
  PG0        spline background (arms3 reading), row step, opt hw 5
  Arow_nf    production background + row step, no flat
usage: f444w_arms.py SEG"""
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.stats import biweight_location
from photutils.background import Background2D, BkgZoomInterpolator, MedianBackground
from scipy.interpolate import SmoothBivariateSpline

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e/scripts")
import arms3 as A  # noqa: E402

warnings.filterwarnings("ignore")
A.X0, A.X1 = 738, 2000
NROW = A.NROW
ITEM = A.ITEM
TRACE = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/spectra/f444w_state/trace.npy")
Y = np.arange(256)
ROWMASK = (Y >= 5) & (Y <= 75)


def row_sub(f90):
    m = biweight_location(f90[:, :, 4:601], axis=2, ignore_nan=True)
    return f90 - m[:, :, None]


def bg_pu(full, refmask):
    model = np.empty((len(full), NROW, 2048))
    for i, f in enumerate(full):
        use = np.isfinite(f) & ~refmask & ~ROWMASK[:, None]
        v = f[use]
        use &= np.abs(f - np.median(v)) < 3 * np.std(v)
        for a in range(4):
            sl = slice(512 * a, 512 * a + 512)
            b = Background2D(np.where(use[:, sl], f[:, sl], 0.0), 20, mask=~use[:, sl], filter_size=3,
                             bkg_estimator=MedianBackground(), interpolator=BkgZoomInterpolator(order=2))
            model[i, :, sl] = b.background[:NROW]
    return model


def bg_spline(full, refmask):
    model = np.empty((len(full), NROW, 2048))
    for i, f in enumerate(full):
        use = np.isfinite(f) & ~refmask & ~ROWMASK[:, None]
        v = f[use]
        use &= np.abs(f - np.median(v)) < 3 * np.std(v)
        g = np.where(use, f, np.nan)
        for a in range(4):
            c0 = 512 * a
            blk = np.full((260, 520), np.nan)
            blk[:256, :512] = g[:, c0 : c0 + 512]
            b4 = blk.reshape(13, 20, 26, 20).transpose(0, 2, 1, 3).reshape(13, 26, 400)
            cnt = np.isfinite(b4).sum(axis=2)
            with np.errstate(all="ignore"):
                bm = np.nanmedian(b4, axis=2)
                yy = np.nansum(np.where(np.isfinite(b4), (np.arange(13)[:, None, None] * 20 + (np.arange(400) // 20)[None, None, :]), np.nan), axis=2) / np.maximum(cnt, 1)
            xx = np.broadcast_to(np.arange(26) * 20 + 9.5, (13, 26))
            ok = cnt >= 20
            sp = SmoothBivariateSpline(xx[ok], yy[ok], bm[ok], kx=2, ky=2, bbox=[-0.5, 519.5, -0.5, 259.5])
            model[i, :, c0 : c0 + 512] = sp(np.arange(512), np.arange(NROW), grid=True).T
    return model


def trace(f90):
    med = np.nanmedian(f90, axis=0)
    x = np.arange(A.X0, A.X1)
    rows = np.arange(15, 61)
    p = np.clip(med[15:61, A.X0 : A.X1], 0, None)
    yc = (p * rows[:, None]).sum(0) / p.sum(0)
    good = np.isfinite(yc) & (p.sum(0) > np.nanpercentile(p.sum(0), 20))
    c = np.polyfit(x[good], yc[good], 4)
    TRACE.parent.mkdir(parents=True, exist_ok=True)
    np.save(TRACE, np.polyval(c, np.arange(2048)))


def main():
    seg = int(sys.argv[1])
    z = np.load(ITEM / "cache" / "j1102_444" / f"seg{seg:03d}.npz")
    sci, err, errf, bad, refmask, flat = z["sci"], z["err"], z["errf"], z["bad"], z["refmask"], z["flat"]
    sci = np.where(np.concatenate([bad, np.zeros((len(bad), 256 - NROW, 2048), bool)], axis=1), np.nan, sci).astype(np.float64)
    sci[:, refmask] = 0.0
    with np.errstate(all="ignore"):
        scif = sci / np.where(refmask, 1.0, flat)[None]
    sub = sci[:, :NROW]
    med = np.nanmedian(sub, axis=0)
    mad = 1.4826 * np.nanmedian(np.abs(sub - med[None]), axis=0)
    badA = bad | (np.abs(sub - med[None]) > 7 * np.maximum(mad, 1e-9)[None])
    del sub
    fF = scif[:, :NROW]
    if not TRACE.exists():
        yr0 = np.full(2048, 33)
        trace(fF - A.bg_A(fF, yr0, 15))
    yr = np.round(np.load(TRACE)).astype(int)
    out = {"time": z["time"]}

    def save(name, f90, e, hw, only=None):
        box, boxe, opt, opte = A.extract(f90, e, badA, yr, hw, "med")
        if only != "opt":
            out[f"{name}_box"], out[f"{name}_boxe"] = box, boxe
        if only != "box":
            out[f"{name}_opt"], out[f"{name}_opte"] = opt, opte

    save("ctrl", fF - A.bg_A(fF, yr, 15), errf, 5)
    save("E4", fF - A.bg_A(fF, yr, 13), errf, 4)
    fN = sci[:, :NROW]
    rr = row_sub(fN.copy())
    save("Arow_nf", rr - A.bg_A(rr, yr, 15), err, 5, only="opt")
    base = fN - bg_pu(sci, refmask)
    save("PU_norow", base, err, 5, only="opt")
    p0 = row_sub(base)
    save("PU0", p0, err, 5, only="opt")
    save("PU0_hw9", p0, err, 9, only="opt")
    save("PG0", row_sub(fN - bg_spline(sci, refmask)), err, 5, only="opt")
    dest = ITEM / "spectra" / "j1102_444"
    dest.mkdir(parents=True, exist_ok=True)
    tmp = dest / f"seg{seg:03d}.tmp.npz"
    np.savez_compressed(tmp, **out)
    tmp.rename(dest / f"seg{seg:03d}.npz")
    print(f"f444w seg {seg}: arms {sorted(k for k in out if k.endswith(('_box', '_opt')))}", flush=True)


if __name__ == "__main__":
    main()
