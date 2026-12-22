"""HD 209458b F444W, item 4: box spectra with and without SPARTA's row (1/f) step, and an injection test, from the
production-setting calints (item2/cal_prod, our Stage 1-2).

Per calints file: SCI with flagged pixels (DQ DO_NOT_USE) set NaN, columns 738-1999 (production xwindow), a fixed
quadratic trace from the visit's median frame, box half-width 5 (production spec_hw), background a per-column line
beyond 15 rows of the trace in rows 5-63 (production bg_hw 15, bg_deg 1; two 7-sigma passes).
Arms:
  eu        our background
  row_eu    SPARTA's row step first (per-row median of columns 4-599, zhang25_hd189.txt:210-213), then our background
  eu_inj, row_eu_inj   the same after an injected transit: frame - DELTA * s(t) * M, M the visit's median frame
            (the star's light as the detector sees it, window columns included), s(t) a batman transit shape with
            the production orbit but mid-time moved to T_INJ (post-egress baseline). The recovered depth difference
            row_eu_inj minus eu_inj (each paired against its own no-injection arm) is the transit signal the row step
            removes.
usage: process_cal444.py CALDIR OUTDIR [NPROC]       writes OUTDIR/<file>.npz and OUTDIR/trace.npz
"""
import glob
import os
import sys
from multiprocessing import get_context

import numpy as np
from astropy.io import fits

X0, X1 = 738, 2000
HW, BG_HW = 5, 15
WIN = (4, 600)
DELTA = 0.01


def bg_eu(img, yc):
    nint, ny, nx = img.shape
    rows = np.arange(ny)[:, None]
    sel = (rows >= 5) & (np.abs(rows - yc[None, :]) > BG_HW)
    out = np.empty_like(img)
    A1 = (np.arange(ny) - 32.0)[:, None]
    for i in range(nint):
        d = img[i]
        w = sel & np.isfinite(d)
        for _ in range(3):
            W = w.astype(float)
            s0 = W.sum(0); s1 = (W * A1).sum(0); s2 = (W * A1**2).sum(0)
            dd = np.where(w, d, 0.0)
            t0 = dd.sum(0); t1 = (dd * A1).sum(0)
            det = s0 * s2 - s1**2
            with np.errstate(invalid="ignore", divide="ignore"):
                b = (s2 * t0 - s1 * t1) / det
                m = (s0 * t1 - s1 * t0) / det
            model = b[None, :] + m[None, :] * A1
            res = np.where(w, d - model, np.nan)
            sd = 1.4826 * np.nanmedian(np.abs(res), axis=0)
            w = w & (np.abs(np.nan_to_num(res, nan=1e30)) <= 7 * sd[None, :])
        out[i] = d - model
    return out


def box(img, yc):
    cols = np.arange(X0, X1)
    rr = np.round(yc[cols]).astype(int)[None, :] + np.arange(-HW, HW + 1)[:, None]
    cut = img[:, rr, cols[None, :]]
    bad = ~np.isfinite(cut)
    med = np.nanmedian(cut, axis=0)
    num = np.sum(np.where(bad, 0.0, cut), axis=1)
    den = np.sum(np.where(bad, 0.0, med[None]), axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den * np.sum(med, axis=0)[None, :]


def load(path):
    with fits.open(path) as h:
        sci = np.array(h["SCI"].data, dtype=np.float64)
        dq = np.array(h["DQ"].data)
        it = h["INT_TIMES"].data
        s, e = h[0].header["INTSTART"], h[0].header["INTEND"]
    sel = (it["integration_number"] >= s) & (it["integration_number"] <= e)
    t = np.array(it["int_mid_BJD_TDB"][sel], dtype=np.float64)
    sci[(dq & 1) > 0] = np.nan
    assert len(t) == len(sci)
    return sci, t


def trace_from(med):
    cols = np.arange(X0, X1)
    yc = []
    for c in cols:
        prof = np.nan_to_num(med[:, c])
        p = int(np.argmax(prof[8:60])) + 8
        r = np.arange(p - 6, p + 7)
        w = np.clip(prof[r], 0, None)
        yc.append(np.sum(w * r) / np.sum(w))
    co = np.polyfit(cols - 1300.0, np.array(yc), 2)
    return np.polyval(co, np.arange(med.shape[1]) - 1300.0)


def shape(t, t_inj):
    import batman
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = t_inj, 3.52474859, 0.1, 20.0, 90.0, 0.0, 90.0  # about 1.3 h long
    p.limb_dark, p.u = "quadratic", [0.1, 0.1]
    lc = batman.TransitModel(p, t).light_curve(p)
    return (1 - lc) / (1 - lc).max()


def one(a):
    path, out, yc, M, t_inj = a
    sci, t = load(path)
    s = shape(t, t_inj)
    inj = sci - DELTA * s[:, None, None] * M[None]
    res = {}
    for tag, im in (("", sci), ("_inj", inj)):
        row = np.nanmedian(im[:, :, WIN[0]:WIN[1]], axis=2)[:, :, None]
        res["eu" + tag] = box(bg_eu(im, yc), yc)
        res["row_eu" + tag] = box(bg_eu(im - row, yc), yc)
        res["rowoff_box" + tag] = box(np.broadcast_to(row, im.shape).copy(), yc)
    np.savez(os.path.join(out, os.path.basename(path).replace(".fits", ".npz")), time=t, s_inj=s, **res)
    return path


def main():
    cal, out = sys.argv[1], sys.argv[2]
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    os.makedirs(out, exist_ok=True)
    files = sorted(glob.glob(f"{cal}/*calints.fits"))
    # median frame of the visit from every 4th file (time median), and the trace
    stack, times = [], []
    for f in files[::4]:
        sci, t = load(f)
        stack.append(np.nanmedian(sci, axis=0))
        times.append(t)
    M = np.nanmedian(np.array(stack), axis=0)
    M = np.nan_to_num(M)
    yc = trace_from(M)
    tall = np.concatenate([load(f)[1] for f in (files[0], files[-1])])
    # injection mid-time: 1.0 h before the end of the visit (post-egress baseline, checked against the orbit)
    t_inj = tall.max() - 1.0 / 24
    np.savez(os.path.join(out, "trace.npz"), yc=yc, M=M, t_inj=t_inj, delta=DELTA)
    print("files", len(files), "t_inj", t_inj, "visit", tall.min(), tall.max(), flush=True)
    with get_context("fork").Pool(nproc) as pool:
        for p in pool.imap_unordered(one, [(f, out, yc, M, t_inj) for f in files]):
            print("done", os.path.basename(p), flush=True)


if __name__ == "__main__":
    main()
