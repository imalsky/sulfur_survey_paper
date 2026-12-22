"""HD 189733b F322W2: Zhang et al. 2025's extraction window against ours, with optimal extraction.

usage: process_ap322.py SEGFILE OUTDIR

Stage 1 arm A (our Eureka! S1, process_opt.run_s1). Backgrounds: eu (ours, process_bg322.bg_eu) and sparta
(remove_bkd_nircam as coded, flagged pixels interpolated along rows first; process_opt). Optimal extraction as Zhang
et al. 2025 describe it (zhang25_hd189.txt:219-224): the pixel-wise median image of the background-subtracted
integrations (here per segment) is the profile; window half-height HW about the trace; >5 sigma outliers rejected
iteratively (two passes here). Variance: median over integrations of VAR_POISSON + VAR_RNOISE. Half-heights 5
(Zhang) and 9 (our production spec_hw). Writes OUTDIR/ap_<seg>.npz with time and s_<bg>_<hw> (nint, ncol).
"""

import os
import shutil
import sys
import time as _t

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1")
import process_bg322 as pb  # noqa: E402
import process_opt as po  # noqa: E402

TRACE = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/out/trace.npy"
ONEF = (1894, 2044)
HWS = (5, 9)


def optimal(img, flag, V, yc, cols, hw):
    """Optimal spectra of all integrations; profile = median image in the window, two 5-sigma rejection passes."""
    rows = np.round(yc[cols]).astype(int)[None, :] + np.arange(-hw, hw + 1)[:, None]
    cut = img[:, rows, cols[None, :]]                      # (nint, nrow, ncol)
    good = ~flag[:, rows, cols[None, :]] & np.isfinite(cut)
    med = np.nanmedian(np.where(good, cut, np.nan), axis=0)
    P = np.clip(np.nan_to_num(med), 0, None)
    P = P / P.sum(axis=0)
    v = V[rows, cols[None, :]]
    vok = np.isfinite(v) & (v > 0)
    good &= vok[None]
    v = np.where(vok, v, 1.0)
    cutz = np.where(good, cut, 0.0)
    for _ in range(3):
        w = np.where(good, P[None] / v[None], 0.0)
        S = np.sum(w * cutz, axis=1) / np.sum(w * P[None], axis=1)
        z = np.abs(cutz - P[None] * S[:, None, :]) / np.sqrt(v[None])
        new = good & (z <= 5)
        if np.array_equal(new, good):
            break
        good = new
    return S


def main():
    segfile, outdir = sys.argv[1], sys.argv[2]
    po.pb.ECF = pb.ECF  # F322W2 control file (process_bg322 module default)
    seg = os.path.basename(segfile).split("-")[1].split("_")[0]
    work = os.path.join(outdir, "work_ap_" + seg)
    os.makedirs(work, exist_ok=True)
    t0 = _t.time()
    A, dq, var = po.run_s1(segfile, work)
    with fits.open(segfile) as h:
        it = h["INT_TIMES"].data
        istart, iend = h[0].header["INTSTART"], h[0].header["INTEND"]
    sel = (it["integration_number"] >= istart) & (it["integration_number"] <= iend)
    tmid = np.array(it["int_mid_BJD_TDB"][sel], dtype=np.float64)
    nint = A.shape[0]
    assert len(tmid) == nint
    yc = np.load(TRACE)
    static = np.mean((dq & 1) > 0, axis=0) > 0.5
    flag = ((dq & 1) > 0) | static[None]
    spmask = ((dq & ~po.JUMP_DET) > 0) | ~np.isfinite(A)
    im0 = np.where(flag, np.nan, A)
    V = np.median(var, axis=0)
    del var
    img = {"eu": np.empty_like(A), "sparta": np.empty_like(A)}
    for i in range(nint):
        img["eu"][i] = pb.bg_eu(im0[i][None], yc)[0]
        I = po.interp_rows(A[i], spmask[i])
        B = np.nanmedian(I[:, ONEF[0]:ONEF[1]], axis=1)[:, None] + np.median(I[po.BKD_ROWS], axis=0)[None, :]
        img["sparta"][i] = A[i] - B
    log = f"{seg} backgrounds done {(_t.time() - t0) / 60:.1f} min"
    print(log, flush=True)
    cols = np.arange(pb.X0, pb.X1)
    out = {}
    for bg in img:
        for hw in HWS:
            out[f"s_{bg}_{hw}"] = optimal(img[bg], flag, V, yc, cols, hw)
            print(seg, "extracted", bg, hw, flush=True)
    np.savez(os.path.join(outdir, f"ap_{seg}.npz"), time=tmid, **out)
    shutil.rmtree(work, ignore_errors=True)
    print(seg, f"DONE in {(_t.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
