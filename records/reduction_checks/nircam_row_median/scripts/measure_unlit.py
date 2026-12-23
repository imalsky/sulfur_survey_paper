"""Row-by-row test: how much trace-shaped starlight the unlit columns hold, from the real Stage 2 frames.

Median frame over the visit (every 10th integration of every calints file, DQ DO_NOT_USE masked); per column a
straight line in y fitted to rows 5-63 beyond bg_hw of the trace (the production background model) is removed.
P(y): the trace's row profile, the median over the brightest half of the lit columns of the column-normalised
residual. In each unlit column the residual is fitted as a * P(y) (rows 5-63); A = mean of a over the unlit columns,
its error from 200 bootstraps of blocks of 16 columns. Upper limit A_UP = max(A, 0) + 3 sigma, in DN/s per column,
and as a fraction of the median lit-column trace flux. Writes <R>/<target>/unlit_limit.json.
usage: measure_unlit.py TARGET CALDIR
"""
import glob
import json
import os
import re
import sys

import h5py
import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rowcfg import P, R, VISITS  # noqa: E402


def main():
    target, caldir = sys.argv[1], sys.argv[2]
    c0, c1 = VISITS[target]["unlit"]
    T = f"{P}/data/inhouse_reductions/{target}"
    f = glob.glob(f"{T}/nrcalong/Stage3/S3_*/ap*_bg*/*SpecData.h5")[0]
    with h5py.File(f, "r") as h:
        x, yc = h["x"][:], 5 + float(np.nanmedian(h["centroid_y"][:]))
    bg_hw = int(re.search(r"_bg(\d+)", f).group(1))
    frames = []
    for c in sorted(glob.glob(f"{caldir}/*calints.fits")):
        with fits.open(c) as hd:
            s = hd["SCI"].data[::10].astype(np.float64)
            dq = hd["DQ"].data[::10]
        frames.append(np.where((dq & 1) == 0, s, np.nan))
    med = np.nanmedian(np.concatenate(frames), axis=0)
    ny, nx = med.shape
    rows = np.arange(ny)
    sel0 = (rows >= 5) & (np.abs(rows - yc) > bg_hw)
    A = np.vstack([np.ones(ny), rows - 32.0]).T
    res = np.full_like(med, np.nan)
    for c in range(4, nx - 4):
        w = sel0 & np.isfinite(med[:, c])
        if w.sum() < 10:
            continue
        for _ in range(3):
            co = np.linalg.lstsq(A[w], med[w, c], rcond=None)[0]
            r = med[:, c] - A @ co
            sd = 1.4826 * np.nanmedian(np.abs(r[w]))
            w = sel0 & np.isfinite(med[:, c]) & (np.abs(r) <= 7 * sd)
        res[:, c] = med[:, c] - A @ co
    lit = res[5:, x]
    tot = np.nansum(lit, axis=0)
    ok = tot > np.nanpercentile(tot, 50)
    prof = np.nanmedian(lit[:, ok] / tot[ok], axis=0 if False else 1)
    un = res[5:, c0:c1]
    good = np.all(np.isfinite(un), axis=0)
    a = (prof @ np.where(np.isfinite(un), un, 0.0)) / (prof @ prof)
    a = a[good]
    rng = np.random.default_rng(3)
    nb = len(a) // 16
    blocks = a[: nb * 16].reshape(nb, 16)
    boots = [blocks[rng.integers(0, nb, nb)].mean() for _ in range(200)]
    amp, sig = float(a.mean()), float(np.std(boots))
    a_up = max(amp, 0.0) + 3 * sig
    trace = float(np.median(tot[ok]))
    out = {"target": target, "unlit_columns": [c0, c1], "a_dn_s_per_col": amp, "a_err": sig,
           "a_up_dn_s_per_col": a_up, "trace_flux_dn_s_per_col_median_bright_half": trace,
           "a_over_trace": amp / trace, "a_up_over_trace": a_up / trace, "n_cols": int(len(a)),
           "row_profile": prof.tolist(), "excess_row_mean": np.nanmean(un, axis=1).tolist()}
    json.dump(out, open(f"{R}/{target}/unlit_limit.json", "w"), indent=1)
    print({k: v for k, v in out.items() if k not in ("row_profile", "excess_row_mean")}, flush=True)


if __name__ == "__main__":
    main()
