"""HD 189733b F322W2 copy (columns 15-1708, box half-width 9, our bg beyond 14, SPARTA 1/f columns 1894-2043,
Fu A row median of columns 1850-2047 as variant fu). Background decomposition: our production Stage 1 (arm A) only, extracted with several background methods.

Variants: eu (ours), zh (Zhang: row 1/f from cols 4-599, then column median of rows 4-10, 57-63), row_eu (row 1/f
then our column linear fit), col_zh (Zhang column median only), eu0 (our exclusion region, column median instead
of a line). Also saves the background each method subtracts inside the box (bgbox_<v>) per integration and column.
The text below is the docstring of process_seg.py, kept for the shared functions.


usage: process_seg.py SEGFILE OUTDIR [--trace TRACE.npy]

Arms (all from the same uncal file, same CRDS context jwst_1535.pmap):
  A    our production Stage 1: Eureka! 1.4 S1 with the saved control file (jump 6 sigma, Eureka ramp fit)
  A0   as A without the jump step
  B1   SPARTA's ramp fit (calibrate.py get_slopes: 5 sigma iterative rejection, its optimal weights) on the
       same calibrated ramps (jwst steps through dark_current), one pass, no median-residual subtraction
  B2   SPARTA's two-pass fit as in Zhang et al. 2025: get_slopes_initial, subtract the segment's median
       residuals (calibrate.py default without --median-residuals), then get_slopes
Each arm is extracted with one fixed box (11 rows about a fixed trace) after background subtraction:
  eu  per-column linear fit beyond 15 rows of the trace in rows 5-63 (our Eureka! S3 bg_hw 15, bg_deg 1)
  zh  Zhang et al. 2025: per-row median of columns 4-599 (1/f), then per-column median of rows 4-10 and 57-63
Writes OUTDIR/<seg>.npz with time and spectra[arm_bg] (nint, ncols) for columns 738-1999.
"""

import copy
import glob
import os
import shutil
import sys
import time as _t

import numpy as np
from astropy.io import fits

X0, X1 = 15, 1709
TOP_MARGIN = 4
HW = 9
BG_HW = 14
CRDS = "/scratch/imalsky/crds_cache/references/jwst/nircam/"
ECF = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F322W2/ecf/nrcalong/s1/"
       "S1_hd189733b_f322w2_nrcalong.ecf")


def log(*a):
    print(_t.strftime("%H:%M:%S"), *a, flush=True)


def _w(l, j, N):
    """SPARTA's weight expression (numexpr string in calibrate.py), in numpy."""
    el = np.exp(l)
    return el * (1 - np.exp(-j * l)) * (np.exp(j * l - l * N) - el) / (el - 1) ** 2 / (el + np.exp(-l * N))


# ---------------- SPARTA ramp fitting, from ideasrule/sparta calibrate.py (commit c0fc625), NIRCam branch ----
def get_slopes_initial(after_gain, read_noise, bad_grps=0):
    N_grp = after_gain.shape[1]
    ignore_last = 0
    N = N_grp - 1 - ignore_last - bad_grps
    j = np.array(np.arange(1, N + 1), dtype=np.float64)
    R = read_noise[TOP_MARGIN:]
    cutout = after_gain[:, bad_grps:N_grp - ignore_last, TOP_MARGIN:]
    signal_estimate = (cutout[:, -1] - cutout[:, 0]) / N
    error = np.zeros(signal_estimate.shape)
    diff_array = np.diff(cutout, axis=1)
    for i in range(len(cutout)):
        ratio_estimate = signal_estimate[i] / R**2
        ratio_estimate[ratio_estimate < 1e-6] = 1e-6
        l = np.arccosh(1 + ratio_estimate / 2)[:, :, np.newaxis]
        weights = -R[:, :, np.newaxis]**-2 * _w(l, j, N)
        signal_estimate[i] = np.sum(diff_array[i].transpose(1, 2, 0) * weights, axis=2) / np.sum(weights, axis=2)
        error[i] = 1. / np.sqrt(np.sum(weights, axis=2))
    full_signal_estimate = (after_gain[:, -1] - after_gain[:, 0]) / N
    full_signal_estimate[:, TOP_MARGIN:] = signal_estimate
    if N_grp == 2:
        median_residuals = np.zeros(after_gain.shape[1:])
    else:
        residuals = after_gain - (full_signal_estimate * np.arange(N_grp)[:, None, None, None]).transpose((1, 0, 2, 3))
        median_residuals = np.median(residuals, axis=0)
        median_residuals -= np.median(median_residuals, axis=0)
    return full_signal_estimate, median_residuals


def get_slopes(after_gain, read_noise, max_iter=100, sigma=5, bad_grps=0):
    N_grp = after_gain.shape[1]
    ignore_last = 0
    N = N_grp - 1 - ignore_last - bad_grps
    j = np.array(np.arange(1, N + 1), dtype=np.float64)
    R = read_noise[TOP_MARGIN:]
    cutout = after_gain[:, bad_grps:N_grp - ignore_last, TOP_MARGIN:]
    diff_array = np.diff(cutout, axis=1)
    signal_estimate = np.clip(np.median(diff_array, axis=1), 0, None)
    noise = np.sqrt(2 * R[np.newaxis, ]**2 + signal_estimate)
    bad_mask = np.zeros(diff_array.shape, dtype=bool)
    pixel_bad_mask = np.zeros(signal_estimate.shape, dtype=bool)
    for iteration in range(max_iter):
        old_bad_mask = np.copy(bad_mask)
        for i in range(len(cutout)):
            ratio_estimate = signal_estimate[i] / R**2
            ratio_estimate[ratio_estimate < 1e-6] = 1e-6
            l = np.arccosh(1 + ratio_estimate / 2)[:, :, np.newaxis]
            weights = -R[:, :, np.newaxis]**-2 * _w(l, j, N)
            z_scores = (diff_array[i] - signal_estimate[i, np.newaxis]) / noise[i, np.newaxis]
            bad_mask[i] = np.absolute(z_scores) > sigma
            weights[bad_mask[i].transpose(1, 2, 0)] = 0
            weights_sum = np.sum(weights, axis=2)
            if np.sum(weights_sum == 0) > 0:
                bad_pos = np.nonzero(weights_sum == 0)
                pixel_bad_mask[i][bad_pos] = True
                weights[bad_pos] += 1
            slightly_bad = np.sum(bad_mask[i], axis=0) > sigma
            pixel_bad_mask[i][slightly_bad] = True
            signal_estimate[i] = np.sum(diff_array[i].transpose(1, 2, 0) * weights, axis=2) / np.sum(weights, axis=2)
        num_changed = np.sum(old_bad_mask != bad_mask)
        if num_changed == 0:
            break
        log("  sparta iteration", iteration, "changed", num_changed)
    full_signal_estimate = (after_gain[:, -1] - after_gain[:, 0]) / N
    full_signal_estimate[:, TOP_MARGIN:] = signal_estimate
    full_pixel_mask = np.zeros(full_signal_estimate.shape, dtype=bool)
    full_pixel_mask[:, TOP_MARGIN:] = pixel_bad_mask
    return full_signal_estimate, full_pixel_mask, int(bad_mask.sum())


# ---------------- Eureka! S1 with the ramp captured ---------------------------------------------------------
def run_eureka_s1(segfile, work):
    """Return (rateints A, dq A, rateints A0, ramp data DN float32, meta of ramp model)."""
    from eureka.S1_detector_processing import s1_process
    from eureka.lib import readECF

    ind = os.path.join(work, "in")
    os.makedirs(ind, exist_ok=True)
    link = os.path.join(ind, os.path.basename(segfile))
    if not os.path.exists(link):
        os.symlink(segfile, link)
    ecfdir = os.path.join(work, "ecf") + "/"
    os.makedirs(ecfdir, exist_ok=True)
    lines = open(ECF).read().splitlines()
    out = []
    for ln in lines:
        k = ln.split()[0] if ln.strip() and not ln.startswith("#") else None
        if k == "topdir":
            ln = f"topdir {work}/"
        elif k == "inputdir":
            ln = "inputdir in/"
        elif k == "outputdir":
            ln = "outputdir S1/"
        elif k == "maximum_cores":
            ln = "maximum_cores 'none'"
        elif k == "isplots_S1":
            ln = "isplots_S1 0"
        out.append(ln)
    out.append("save_results False")
    open(ecfdir + "S1_seg.ecf", "w").write("\n".join(out) + "\n")

    cap = {}
    orig_run = s1_process.EurekaS1Pipeline.run

    def capture_run(self, filename):
        self.save_results = False
        jr = self.jump.run
        rr = self.ramp_fit.run

        def jump_cap(x):
            y = jr(x)
            cap["A_jumpflags"] = int(np.sum((np.array(y.groupdq) & 4) > 0))
            return y

        def rf_cap(x):
            out = rr(x)
            cap["A"] = (np.array(out[1].data, dtype=np.float64), np.array(out[1].dq))
            return out

        self.jump.run = jump_cap
        self.ramp_fit.run = rf_cap
        res = orig_run(self, filename)
        return res

    s1_process.EurekaS1Pipeline.run = capture_run
    try:
        s1_process.rampfitJWST("seg", ecf_path=ecfdir)
    finally:
        s1_process.EurekaS1Pipeline.run = orig_run
    return cap


def sub_cut(path, ext, xs, ys, ny, nx):
    with fits.open(path) as h:
        arr = np.array(h[ext].data, dtype=np.float64)
        sx = int(h[0].header.get("SUBSTRT1", 1)) - 1
        sy = int(h[0].header.get("SUBSTRT2", 1)) - 1
    return arr[ys - sy: ys - sy + ny, xs - sx: xs - sx + nx]


# ---------------- extraction ---------------------------------------------------------------------------------
def bg_eu(img, yc):
    """Per-column linear background beyond BG_HW of the trace, rows 5-63, two 7-sigma clipping passes."""
    nint, ny, nx = img.shape
    rows = np.arange(ny)[:, None]
    sel = (rows >= 5) & (np.abs(rows - yc[None, :]) > BG_HW)  # (ny, nx)
    out = np.empty_like(img)
    A = np.vstack([np.ones(ny), np.arange(ny) - 32.0]).T
    for i in range(nint):
        d = img[i]
        w = sel & np.isfinite(d)
        for _ in range(3):
            # weighted LSQ per column with 0/1 weights
            W = w.astype(float)
            s0 = W.sum(0); s1 = (W * A[:, 1:2]).sum(0); s2 = (W * A[:, 1:2] ** 2).sum(0)
            dd = np.where(w, d, 0.0)
            t0 = dd.sum(0); t1 = (dd * A[:, 1:2]).sum(0)
            det = s0 * s2 - s1 ** 2
            b = (s2 * t0 - s1 * t1) / det
            m = (s0 * t1 - s1 * t0) / det
            model = b[None, :] + m[None, :] * A[:, 1:2]
            res = np.where(w, d - model, np.nan)
            sd = 1.4826 * np.nanmedian(np.abs(res), axis=0)
            w = w & (np.abs(np.nan_to_num(res, nan=1e30)) <= 7 * sd[None, :])
        out[i] = d - model
    return out


def bg_zh(img):
    """Zhang et al. 2025: row median of columns 4-599 (F444W), then column median of rows 4-10 and 57-63."""
    out = img - np.nanmedian(img[:, :, 1894:2044], axis=2)[:, :, None]
    rows = np.r_[4:11, 57:64]
    out = out - np.nanmedian(out[:, rows, :], axis=1)[:, None, :]
    return out


def box(img, yc, badmask):
    """Box sum of 11 rows about yc per column; flagged pixels replaced by the scaled median-frame value."""
    nint = img.shape[0]
    cols = np.arange(X0, X1)
    rr = (np.round(yc[cols]).astype(int)[None, :] + np.arange(-HW, HW + 1)[:, None])  # (11, ncol)
    cut = img[:, rr, cols[None, :]]  # (nint, 11, ncol)
    bad = badmask[:, rr, cols[None, :]] | ~np.isfinite(cut)
    med = np.nanmedian(np.where(bad, np.nan, cut), axis=0)  # (11, ncol)
    good = ~bad
    num = np.sum(np.where(good, cut, 0.0), axis=1)
    den = np.sum(np.where(good, med[None], 0.0), axis=1)
    tot = np.sum(med, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        spec = num / den * tot[None, :]
    return spec, int(bad.sum())


def trace_from(img_med):
    """Fixed trace: flux-weighted row centre per column (rows +-6 about the peak), quadratic in column."""
    ny, nx = img_med.shape
    cols = np.arange(X0, X1)
    yc = []
    for c in cols:
        prof = np.nan_to_num(img_med[:, c], nan=0.0)
        p = int(np.argmax(prof[8:60])) + 8
        r = np.arange(p - 6, p + 7)
        w = np.clip(prof[r], 0, None)
        yc.append(np.sum(w * r) / np.sum(w))
    yc = np.array(yc)
    ok = np.isfinite(yc)
    co = np.polyfit(cols[ok] - 1300.0, yc[ok], 2)
    assert np.all(np.isfinite(co)), co
    full = np.polyval(co, np.arange(nx) - 1300.0)
    return full, co


def main():
    segfile, outdir = sys.argv[1], sys.argv[2]
    trace_path = sys.argv[sys.argv.index("--trace") + 1] if "--trace" in sys.argv else None
    seg = os.path.basename(segfile).split("-")[1].split("_")[0]
    work = os.path.join(outdir, "work_" + seg)
    os.makedirs(work, exist_ok=True)
    t0 = _t.time()
    log(seg, "Eureka S1 arms")
    cap = run_eureka_s1(segfile, work)
    with fits.open(segfile) as h:
        it = h["INT_TIMES"].data
        istart = h[0].header["INTSTART"]
        iend = h[0].header["INTEND"]
    sel = (it["integration_number"] >= istart) & (it["integration_number"] <= iend)
    tmid = np.array(it["int_mid_BJD_TDB"][sel], dtype=np.float64)
    A, dqA = cap["A"]
    nint, ny, nx = A.shape
    assert len(tmid) == nint, (len(tmid), nint)
    log(seg, "A done", A.shape, f"{(_t.time()-t0)/60:.1f} min")
    yc = np.load(trace_path)
    static = np.mean((dqA & 1) > 0, axis=0) > 0.5
    flagA = ((dqA & 1) > 0) | static[None]
    im0 = np.where(flagA, np.nan, A)
    rowoff = np.nanmedian(im0[:, :, 1894:2044], axis=2)[:, :, None]
    variants = {
        "eu": bg_eu(im0, yc),
        "zh": bg_zh(im0),
        "row_eu": bg_eu(im0 - rowoff, yc),
        "col_zh": im0 - np.nanmedian(im0[:, np.r_[4:11, 57:64], :], axis=1)[:, None, :],
        "eu0": bg_eu0(im0, yc),
        "fu": im0 - np.nanmedian(im0[:, :, 1850:2048], axis=2)[:, :, None],
    }
    spectra, bgbox = {}, {}
    raw, _ = box(im0, yc, flagA)
    for k, im in variants.items():
        spectra[k], _ = box(im, yc, flagA)
        bgbox[k] = raw - spectra[k]
        log(seg, "extracted", k)
    np.savez(os.path.join(outdir, f"{seg}.npz"), time=tmid, raw=raw, rowoff_box=box(np.broadcast_to(rowoff, im0.shape).copy(), yc, flagA)[0],
             **spectra, **{f"bgbox_{k}": v for k, v in bgbox.items()})
    shutil.rmtree(work, ignore_errors=True)
    log(seg, f"DONE in {(_t.time()-t0)/60:.1f} min")


def bg_eu0(img, yc):
    """Our exclusion region (beyond 15 rows of the trace, rows 5-63), per-column median instead of a line."""
    rows = np.arange(img.shape[1])[:, None]
    sel = (rows >= 5) & (np.abs(rows - yc[None, :]) > BG_HW)
    m = np.where(sel[None], img, np.nan)
    return img - np.nanmedian(m, axis=1)[:, None, :]


if __name__ == "__main__":
    main()
