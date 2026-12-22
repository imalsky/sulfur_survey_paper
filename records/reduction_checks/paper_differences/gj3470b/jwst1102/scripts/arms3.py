"""Stage 3 arms on one cached segment (stage1_cache.py). Every arm uses the item2 fixed trace and the same
extraction code; arms differ by flat field, background, reference-pixel re-run, row (1/f) step, aperture, profile.

Background models
  bgA(hw)   production-like: per column, rows 5-63 with |y - trace| > hw, linear in y, 7-sigma MAD clipping.
  bgP       Pegasus as stated (Beatty et al. 2024 A.1.1, beatty.txt:1089-1104): rows 5-75 and 130-140 masked, one
            3-sigma clip of the unmasked pixels (global, or per amplifier), per amplifier a 2nd-order surface through
            20x20-pixel box medians ('spline': scipy SmoothBivariateSpline kx=ky=2 default smoothing; 'mesh':
            the box-median mesh interpolated with an order-2 RectBivariateSpline, s=0), extrapolated over the mask.
            Reference pixels are excluded from the fit.
Reference-pixel re-run (beatty.txt:1105-1110, hxrg-ref-pixel): per amplifier and column parity, the mean of the
  reference rows (DQ REFERENCE_PIXEL rows of the subarray) subtracted from those columns. Readings: 'b' = the
  background model was also subtracted from the reference rows first ("subtracted it from the original image
  values"), 'c' = reference rows untouched by the background step. The side-column (fixcol) part is a per-row
  constant and the row step below removes any per-row constant again, so it is not run.
Row step (beatty.txt:1110-1117): biweight location of each row over columns 1800-2043 (or 1800-2047) subtracted.
Extraction: box of +-hw rows, or optimal (Horne) weights with a profile 'med' (median frame, item2) or 'iter'
  (three rounds: profile = time median of data / optimal spectrum, running median of 21 columns along x, renormalised).

usage: arms3.py TAG SEG
"""

import sys
from pathlib import Path

import numpy as np
from astropy.stats import biweight_location
from scipy.interpolate import RectBivariateSpline, SmoothBivariateSpline
from scipy.ndimage import median_filter

ITEM = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e")
TRACE = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item2/spectra/state/trace.npy")
X0, X1 = 15, 1709
NROW = 90
YW0, YW1 = 5, 64


def bg_A(f90, yr, hw):
    """Per-column linear background (rows YW0..YW1-1, |y - yr| > hw), 7-sigma clipped; returns model (nint, NROW, 2048)."""
    y = np.arange(NROW)[:, None]
    base = (y >= YW0) & (y < YW1) & (np.abs(y - yr[None, :]) > hw)
    rows = np.where(base.any(axis=1))[0]
    ys = rows[:, None].astype(float) * np.ones((1, 2048))
    model = np.empty_like(f90)
    for i, f in enumerate(f90):
        d = f[rows]
        w = base[rows] & np.isfinite(d)
        for _ in range(5):
            dz = np.where(w, d, 0.0)
            s0, sy, syy = w.sum(0), (w * ys).sum(0), (w * ys * ys).sum(0)
            sf, syf = dz.sum(0), (dz * ys).sum(0)
            det = s0 * syy - sy * sy
            b = np.where(det > 0, (s0 * syf - sy * sf) / np.where(det > 0, det, 1), 0.0)
            a = (sf - b * sy) / np.maximum(s0, 1)
            r = d - (a + b * ys)
            sig = 1.4826 * np.nanmedian(np.where(w, np.abs(r), np.nan), axis=0)
            nw = w & (np.abs(r) <= 7 * sig)
            if (nw == w).all():
                break
            w = nw
        model[i] = a[None, :] + b[None, :] * np.arange(NROW)[:, None]
    return model


def bg_P(full, refmask, clip, method):
    """Pegasus background model on rows 0..NROW-1, (nint, NROW, 2048)."""
    y = np.arange(256)
    rowmask = ((y >= 5) & (y <= 75)) | ((y >= 130) & (y <= 140))
    model = np.empty((len(full), NROW, 2048))
    for i, f in enumerate(full):
        use = np.isfinite(f) & ~refmask & ~rowmask[:, None]
        if clip == "global":
            v = f[use]
            use &= np.abs(f - np.median(v)) < 3 * np.std(v)
        else:
            for a in range(4):
                sl = (slice(None), slice(512 * a, 512 * a + 512))
                v = f[sl][use[sl]]
                use[sl] &= np.abs(f[sl] - np.median(v)) < 3 * np.std(v)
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
            if method == "spline":
                sp = SmoothBivariateSpline(xx[ok], yy[ok], bm[ok], kx=2, ky=2, bbox=[-0.5, 519.5, -0.5, 259.5])
                model[i, :, c0 : c0 + 512] = sp(np.arange(512), np.arange(NROW), grid=True).T
            else:
                # mesh: rows of boxes with any valid box; fill missing boxes by column-wise linear interpolation in y
                yc = np.arange(13) * 20 + 9.5
                good_r = ok.sum(1) >= 13
                m = np.empty((good_r.sum(), 26))
                for j in range(26):
                    col = bm[good_r, j]
                    okc = ok[good_r, j]
                    m[:, j] = np.interp(yc[good_r], yc[good_r][okc], col[okc])
                sp = RectBivariateSpline(yc[good_r], np.arange(26) * 20 + 9.5, m, kx=2, ky=2, s=0)
                model[i, :, c0 : c0 + 512] = sp(np.arange(NROW), np.arange(512), grid=True)
    return model


def refpix(f90, refmask):
    """Per amplifier and column parity, subtract the mean of the reference rows (in place, rows 0..NROW-1)."""
    rr = refmask[:NROW]
    refrows = np.where(rr[:, 600])[0]
    for a in range(4):
        for par in (0, 1):
            cols = np.arange(512 * a + par, 512 * a + 512, 2)
            cols = cols[rr[refrows][:, cols].all(axis=0)]
            off = np.nanmean(f90[:, refrows][:, :, cols], axis=(1, 2))
            f90[:, :, 512 * a + par : 512 * a + 512 : 2] -= off[:, None, None]
    return f90


def row_sub(f90, c1):
    m = biweight_location(f90[:, :, 1800:c1], axis=2, ignore_nan=True)
    return f90 - m[:, :, None]


def extract(f, e, b, yr, hw, prof):
    cols = np.arange(X0, X1)
    rr = yr[cols][None, :] + np.arange(-hw, hw + 1)[:, None]
    f, e, b = f[:, rr, cols[None, :]], e[:, rr, cols[None, :]], b[:, rr, cols[None, :]]
    f = np.where(b, np.nan, f)
    M = np.nanmedian(f, axis=0)
    for k in (1, 2, 3):
        nb = np.nanmean(np.stack([np.roll(M, k, axis=1), np.roll(M, -k, axis=1)]), axis=0)
        M = np.where(np.isnan(M), nb, M)
    with np.errstate(all="ignore"):
        scale = np.nansum(f, axis=1) / np.nansum(np.where(np.isnan(f), np.nan, M[None]), axis=1)
    fill = np.where(np.isnan(f), M[None] * scale[:, None, :], f)
    box = fill.sum(axis=1)
    boxe = np.sqrt(np.nansum(np.where(b, np.nan, e) ** 2, axis=1))
    V = np.where(b, np.inf, e**2)
    P = np.clip(M, 0, None)
    P = P / P.sum(axis=0, keepdims=True)
    good0 = ~b & np.isfinite(f)

    def optimal(P):
        good = good0
        for _ in range(3):
            w = np.where(good, P[None] / V, 0.0)
            opt = np.nansum(w * np.where(good, f, 0.0), axis=1) / np.sum(w * P[None], axis=1)
            r = np.abs(f - opt[:, None, :] * P[None]) / np.sqrt(np.where(np.isfinite(V), V, np.nan))
            ng = good & ~(r > 10)
            if (ng == good).all():
                break
            good = ng
        opte = np.sqrt(1.0 / np.sum(np.where(good, P[None] ** 2 / V, 0.0), axis=1))
        return opt, opte

    opt, opte = optimal(P)
    if prof == "iter":
        for _ in range(3):
            with np.errstate(all="ignore"):
                R = np.nanmedian(np.where(good0, f, np.nan) / opt[:, None, :], axis=0)
            R = np.where(np.isfinite(R), R, 0.0)
            P = np.clip(median_filter(R, size=(1, 21), mode="nearest"), 0, None)
            P = P / P.sum(axis=0, keepdims=True)
            opt, opte = optimal(P)
    return box, boxe, opt, opte


def main():
    tag, seg = sys.argv[1], int(sys.argv[2])
    z = np.load(ITEM / "cache" / tag / f"seg{seg:03d}.npz")
    sci, err, errf, bad, refmask, flat = z["sci"], z["err"], z["errf"], z["bad"], z["refmask"], z["flat"]
    yr = np.round(np.load(TRACE)).astype(int)
    sci = np.where(np.concatenate([bad, np.zeros((len(bad), 256 - NROW, 2048), bool)], axis=1), np.nan, sci).astype(np.float64)
    # jwst 2.0.1 rateints carry NaN at reference pixels; jwst 1.10.2 wrote 0 there [I], and after the Stage 1 refpix
    # step their mean is 0 by construction, so they are set to 0 (noise not modelled)
    sci[:, refmask] = 0.0
    with np.errstate(all="ignore"):
        scif = sci / np.where(refmask, 1.0, flat)[None]
    sub = sci[:, :NROW]
    med = np.nanmedian(sub, axis=0)
    mad = 1.4826 * np.nanmedian(np.abs(sub - med[None]), axis=0)
    badA = bad | (np.abs(sub - med[None]) > 7 * np.maximum(mad, 1e-9)[None])
    del sub
    out = {"time": z["time"]}

    def save(name, f90, e, hw=9, prof="med", only=None):
        box, boxe, opt, opte = extract(f90, e, badA, yr, hw, prof)
        if only != "opt":
            out[f"{name}_box"], out[f"{name}_boxe"] = box, boxe
        if only != "box":
            out[f"{name}_opt"], out[f"{name}_opte"] = opt, opte

    # production-like arms
    fF = scif[:, :NROW]
    save("ctrl", fF - bg_A(fF, yr, 14), errf)
    fN = sci[:, :NROW]
    save("A_noflat", fN - bg_A(fN, yr, 14), err)
    save("A_hw5", fF - bg_A(fF, yr, 14), errf, hw=5)
    save("E5", fF - bg_A(fF, yr, 13), errf, hw=5)  # their Eureka! S3: bg_hw 13, spec_hw 5
    save("A_bg13", fF - bg_A(fF, yr, 13), errf)
    # Pegasus arms (no flat unless named)
    for clip, method, key in (("global", "spline", "g_s"), ("amp", "spline", "a_s"), ("global", "mesh", "g_m")):
        mdl = bg_P(sci, refmask, clip, method)
        base = sci[:, :NROW] - mdl
        if key == "g_s":
            save("PG0", row_sub(base.copy(), 2044), err, only="opt")
            # reading c (reference rows untouched by the background step) equals PG0: the rows are 0, the offsets 0
            fb = row_sub(refpix(base.copy(), refmask), 2044)
            save("PGb", fb, err)
            save("PGb_hw5", fb, err, hw=5, only="opt")
            save("PGb_hw15", fb, err, hw=15, only="opt")
            save("PGb_iter", fb, err, prof="iter", only="opt")
            save("PGb_r2048", row_sub(refpix(base.copy(), refmask), 2048), err, only="opt")
            mdlf = bg_P(scif, refmask, clip, method)
            save("PGb_flat", row_sub(refpix(scif[:, :NROW] - mdlf, refmask), 2044), errf, only="opt")
            del mdlf
        else:
            save(f"PGb_{key}", row_sub(refpix(base, refmask), 2044), err, only="opt")
        del mdl
    dest = ITEM / "spectra" / tag
    dest.mkdir(parents=True, exist_ok=True)
    tmp = dest / f"seg{seg:03d}.tmp.npz"
    np.savez_compressed(tmp, **out)
    tmp.rename(dest / f"seg{seg:03d}.npz")
    print(f"{tag} seg {seg}: arms {sorted(k for k in out if k.endswith(('_box', '_opt')))}", flush=True)


if __name__ == "__main__":
    main()
