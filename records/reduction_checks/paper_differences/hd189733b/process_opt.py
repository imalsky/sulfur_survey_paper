"""Background differences of HD 189733b NIRCam through the production optimal-extraction weights.

usage: process_opt.py FILTER SEGFILE OUTDIR      (FILTER F322W2 or F444W)

Stage 1 arm A (our production Eureka! S1, as process_bg322.py) is rerun on one segment. Per integration, the
background image each method subtracts is built per pixel:
  eu         our Stage 3 background: per-column line in y beyond bg_hw of the trace, rows 5-63, 7-sigma clipping
  sparta     SPARTA remove_bkd_nircam as coded: flagged pixels (DQ > 0 except JUMP_DET) interpolated along each row
             (rows >= 4) first, then row median of the 1/f window plus column median of rows 4-10 and 57-63, both
             taken from the interpolated frame (sparta_src/remove_bkd.py; constants.py BKD_REG_TOP/BOT, windows)
  zh         as sparta, but the column median taken after the row step (the paper's description)
  sparta_ni, zh_ni  the same without interpolation (flagged pixels NaN in the medians): the box emulation's form
  rowonly    row median of the 1/f window only (interpolated frame)
  fu         Fu et al. 2024 analysis A: row median of the unilluminated columns only, no interpolation
  raw        nothing
The change of the optimal spectrum is delta_X(t, x) = sum_y W_t(y, x) (B_eu - B_X)(y, x) over the production
aperture, with Eureka! 1.4 optimize() weights W = P M / V / sum(P^2 M / V): P the production median-frame profile
(SpecData medflux, aperture src_ypos 28 +- spec_hw in the straightened frame), M the odd-DQ mask (dqmask), V the
median over integrations of VAR_POISSON + VAR_RNOISE. Raw rows are matched to the straightened rows by the integer
column shift that best correlates the segment median frame with medflux.
Also saved: delta_box_X over the box rows of the earlier emulation (sanity gate), and 6-row box spectra s6_eu and
s6_fu about the trace (Fu A's 6-pixel aperture).
Writes OUTDIR/opt_<seg>.npz.
"""

import glob
import os
import shutil
import sys
import time as _t

import h5py
import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
import process_bg322 as pb  # noqa: E402

PAPER = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
CFG = {
    "F322W2": dict(x0=15, x1=1709, spec_hw=9, bg_hw=14, onef=(1894, 2044), fu=(1850, 2048),
                   ecf=f"{PAPER}/data/inhouse_reductions/HD189733b_F322W2/ecf/nrcalong/s1/S1_hd189733b_f322w2_nrcalong.ecf",
                   s3=f"{PAPER}/data/inhouse_reductions/HD189733b_F322W2/nrcalong/Stage3/S3_*/ap9_bg14/*SpecData.h5",
                   trace=f"{PAPER}/scratch/overnight/item1/out/trace.npy", box_hw=9),
    "F444W": dict(x0=738, x1=2000, spec_hw=5, bg_hw=15, onef=(4, 600), fu=(0, 512),
                  ecf=f"{PAPER}/data/inhouse_reductions/HD189733b_F444W/ecf/nrcalong/s1/S1_hd189733b_f444w_nrcalong.ecf",
                  s3=f"{PAPER}/data/inhouse_reductions/HD189733b_F444W/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5",
                  trace=f"{PAPER}/scratch/nircam_miri_diffs/item1/out/trace.npy", box_hw=5),
}
SRC = 28  # production src_ypos after straightening (index in the ywindow 5-64 frame)
Y0 = 5    # ywindow start
BKD_ROWS = np.r_[4:11, 57:64]  # SPARTA constants.py BKD_REG_TOP [N_REF, N_REF + 7], BKD_REG_BOT [57, 64]
N_REF = 4
JUMP_DET = 4


def log(*a):
    print(_t.strftime("%H:%M:%S"), *a, flush=True)


def run_s1(segfile, work):
    """Eureka! S1 arm A; returns rateints data, dq, var_poisson + var_rnoise (DN/s units)."""
    from eureka.S1_detector_processing import s1_process

    ind = os.path.join(work, "in")
    os.makedirs(ind, exist_ok=True)
    link = os.path.join(ind, os.path.basename(segfile))
    if not os.path.exists(link):
        os.symlink(segfile, link)
    ecfdir = os.path.join(work, "ecf") + "/"
    os.makedirs(ecfdir, exist_ok=True)
    out = []
    for ln in open(pb.ECF).read().splitlines():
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
        rr = self.ramp_fit.run

        def rf_cap(x):
            o = rr(x)
            m = o[1]
            cap["A"] = (np.array(m.data, dtype=np.float64), np.array(m.dq),
                        np.array(m.var_poisson, dtype=np.float64) + np.array(m.var_rnoise, dtype=np.float64))
            return o

        self.ramp_fit.run = rf_cap
        return orig_run(self, filename)

    s1_process.EurekaS1Pipeline.run = capture_run
    try:
        s1_process.rampfitJWST("seg", ecf_path=ecfdir)
    finally:
        s1_process.EurekaS1Pipeline.run = orig_run
    return cap["A"]


def interp_rows(img, mask):
    """remove_bkd_nircam: each row >= N_REF linearly interpolated along x over masked pixels."""
    out = img.copy()
    xs = np.arange(img.shape[1])
    for y in range(N_REF, img.shape[0]):
        g = ~mask[y]
        out[y] = np.interp(xs, xs[g], img[y, g])
    return out


def column_shifts(medraw, medflux, cols, guess):
    """Integer shift per column: raw row = straightened index + Y0 + shift (best correlation, within 2 of guess)."""
    sh = np.empty(len(cols), int)
    ny = medflux.shape[0]
    for j, c in enumerate(cols):
        best = None
        for s in range(guess[j] - 2, guess[j] + 3):
            r = np.arange(ny) + Y0 + s
            ok = (r >= 0) & (r < medraw.shape[0])
            a, b = medflux[ok, j], medraw[r[ok], c]
            g = np.isfinite(a) & np.isfinite(b)
            cc = np.corrcoef(a[g], b[g])[0, 1]
            if best is None or cc > best[0]:
                best = (cc, s)
        sh[j] = best[1]
    return sh


def main():
    filt, segfile, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    c = CFG[filt]
    pb.X0, pb.X1, pb.BG_HW, pb.HW, pb.ECF = c["x0"], c["x1"], c["bg_hw"], c["box_hw"], c["ecf"]
    seg = os.path.basename(segfile).split("-")[1].split("_")[0]
    work = os.path.join(outdir, "work_opt_" + seg)
    os.makedirs(work, exist_ok=True)
    t0 = _t.time()
    A, dq, var = run_s1(segfile, work)
    with fits.open(segfile) as h:
        it = h["INT_TIMES"].data
        istart, iend = h[0].header["INTSTART"], h[0].header["INTEND"]
    sel = (it["integration_number"] >= istart) & (it["integration_number"] <= iend)
    tmid = np.array(it["int_mid_BJD_TDB"][sel], dtype=np.float64)
    nint, ny, nx = A.shape
    assert len(tmid) == nint
    log(seg, "S1 done", A.shape, f"{(_t.time() - t0) / 60:.1f} min")
    yc = np.load(c["trace"])
    static = np.mean((dq & 1) > 0, axis=0) > 0.5
    flag = ((dq & 1) > 0) | static[None]           # our dqmask (odd DQ) plus static flags
    spmask = ((dq & ~JUMP_DET) > 0) | ~np.isfinite(A)  # SPARTA: dq > 0 (jump flags are not in its mask)
    im0 = np.where(flag, np.nan, A)
    cols = np.arange(c["x0"], c["x1"])
    with h5py.File(glob.glob(c["s3"])[0], "r") as h:
        medflux = h["medflux"][:]
    medraw = np.nanmedian(im0, axis=0)
    guess = np.round(yc[cols]).astype(int) - (SRC + Y0)
    sh = column_shifts(medraw, medflux, cols, guess)
    log(seg, "shift - trace guess, counts", np.unique(sh - guess, return_counts=True))
    hw = c["spec_hw"]
    k = np.arange(SRC - hw, SRC + hw + 1)
    rows = k[:, None] + Y0 + sh[None, :]           # (naper, ncol) raw rows of the production aperture
    assert rows.min() >= 0 and rows.max() < ny
    P = np.clip(medflux[k, :], 0, None)
    P = P / P.sum(axis=0)
    V = np.median(var, axis=0)[rows, cols[None, :]]
    Vok = np.isfinite(V) & (V > 0)  # flagged pixels carry no variance; they are masked as in optimize()
    log(seg, "aperture pixels without a variance:", int((~Vok).sum()))
    brow = np.round(yc[cols]).astype(int)[None, :] + np.arange(-c["box_hw"], c["box_hw"] + 1)[:, None]
    r6 = np.floor(yc[cols]).astype(int)[None, :] + np.arange(-2, 4)[:, None]  # 6 rows about the trace
    names = ["zh", "sparta", "zh_ni", "sparta_ni", "rowonly", "fu", "raw"]
    d_opt = {n: np.empty((nint, len(cols)), np.float32) for n in names}
    d_box = {n: np.empty((nint, len(cols)), np.float32) for n in ("sparta_ni", "zh_ni", "fu", "raw")}
    s6 = {n: np.empty((nint, len(cols)), np.float64) for n in ("eu", "fu")}
    f0, f1 = c["onef"]
    u0, u1 = c["fu"]
    for i in range(nint):
        d = im0[i]
        Beu = d - pb.bg_eu(d[None], yc)[0]
        I = interp_rows(A[i], spmask[i])
        rmed = np.nanmedian(I[:, f0:f1], axis=1)[:, None]
        rmed_ni = np.nanmedian(d[:, f0:f1], axis=1)[:, None]
        B = {
            "sparta": rmed + np.median(I[BKD_ROWS], axis=0)[None, :],
            "zh": rmed + np.median((I - rmed)[BKD_ROWS], axis=0)[None, :],
            "sparta_ni": rmed_ni + np.nanmedian(d[BKD_ROWS], axis=0)[None, :],
            "zh_ni": rmed_ni + np.nanmedian((d - rmed_ni)[BKD_ROWS], axis=0)[None, :],
            "rowonly": np.broadcast_to(rmed, d.shape),
            "fu": np.broadcast_to(np.nanmedian(d[:, u0:u1], axis=1)[:, None], d.shape),
            "raw": np.zeros_like(d),
        }
        Mk = ~flag[i][rows, cols[None, :]] & Vok
        Wt = np.where(Mk, P / np.where(Vok, V, 1.0), 0.0)
        Wt = Wt / np.sum(P * Wt, axis=0)
        mb = ~flag[i][brow, cols[None, :]]
        for n in names:
            dB = (Beu - B[n])[rows, cols[None, :]]
            d_opt[n][i] = np.sum(np.where(Mk, Wt * dB, 0.0), axis=0)
            if n in d_box:
                db = (Beu - B[n])[brow, cols[None, :]]
                d_box[n][i] = np.nansum(np.where(mb, db, np.nan), axis=0) * brow.shape[0] / mb.sum(axis=0)
        for n, img in (("eu", d - Beu), ("fu", d - B["fu"])):
            cut = img[r6, cols[None, :]]
            g = np.isfinite(cut)
            s6[n][i] = np.nansum(cut, axis=0) * r6.shape[0] / g.sum(axis=0)
    np.savez(os.path.join(outdir, f"opt_{seg}.npz"), time=tmid, shift=sh,
             **{f"dopt_{n}": v for n, v in d_opt.items()}, **{f"dbox_{n}": v for n, v in d_box.items()},
             **{f"s6_{n}": v for n, v in s6.items()})
    shutil.rmtree(work, ignore_errors=True)
    log(seg, f"DONE in {(_t.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
