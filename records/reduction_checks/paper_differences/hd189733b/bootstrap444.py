"""Moving-block bootstrap of the paired slope change (variant minus reference) for HD 189733b F444W.

usage: bootstrap.py DIR REF VARIANT[,VARIANT...] [NBOOT] [BLOCK]
DIR holds seg*.npz of one run (out/ for the Stage 1 arms, outbg/ for the background variants; in outbg the
derived variant 'sparta' = col_zh - rowoff_box). Per bin, the reference is fitted with fitlib.Fitter as in
fit_bg.py; the paired regression r = f_X - f_ref on [1, t, exp(-r1 tau), -s(t)] gives Delta. Each replicate
resamples integrations in moving blocks of BLOCK (default 20), the SAME blocks for every bin, refits Delta in every
bin and takes the slope of Delta over wavelength (weights 1/sigma_bar, the pass bar's fixed weights). Reported:
point slope, bootstrap std, 16/50/84 percentiles. Writes DIR/bootstrap_<REF>_<VARIANT>.csv and prints a summary.
"""

import glob
import sys

import h5py
import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f444w_slope")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1")
from fitlib import CLIP, TIME_OFFSET, Fitter, lcfile  # noqa: E402
from fit_arms import BASE, TOP  # noqa: E402


OUTD = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/f444w"


def main():
    d, ref, variants = sys.argv[1], sys.argv[2], sys.argv[3].split(",")
    nboot = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    block = int(sys.argv[5]) if len(sys.argv) > 5 else 20
    files = sorted(glob.glob(f"{d}/seg*.npz"))
    assert len(files) == 11, f"need all 11 segments, found {len(files)}"
    segs = [np.load(f) for f in files]
    t = np.concatenate([s["time"] for s in segs]) - TIME_OFFSET
    cat = {k: np.concatenate([s[k] for s in segs], axis=0) for k in segs[0].files if k != "time" and segs[0][k].ndim == 2}
    if "col_zh" in cat:
        cat["sparta"] = cat["col_zh"] - cat["rowoff_box"]
        cat["rowonly"] = cat["raw"] - cat["rowoff_box"]  # Fu et al. 2024 analysis A form: row offset only
    keys = [ref] + variants
    with h5py.File(glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5")[0], "r") as h:
        wave = h["wave_1d"][:]
        tprod = h["time"][:] - TIME_OFFSET
    assert np.allclose(t, tprod, atol=2e-6)
    dd = xr.open_dataset(lcfile("pub"))
    wlo, whi, ldq = dd.wave_low.values, dd.wave_hi.values, dd["exotic-ld_quad"].values
    dd.close()
    sl = t > tprod[CLIP] - 1e-7
    nancol = np.zeros(len(wave), bool)
    for k in keys:
        nancol |= np.isnan(cat[k]).any(axis=0)
    base = pd.read_csv(BASE)
    sig = np.hypot(base.e_emcee.values, base.e_pub.values)
    wmid = 0.5 * (wlo + whi)
    x = wmid - wmid.mean()
    # per bin: design matrix and r for each variant on the common good points
    per_bin = []
    for ib in range(len(wlo)):
        cols = (wave >= wlo[ib]) & (wave < whi[ib]) & np.logical_not(nancol)
        lcs = {k: np.nansum(cat[k][:, cols], axis=1)[sl] for k in keys}
        ok = np.ones(sl.sum(), bool)
        for k in keys:
            med = pd.Series(lcs[k]).rolling(31, center=True, min_periods=5).median().to_numpy()
            r = lcs[k] / med - 1
            ok &= np.isfinite(r) & (np.abs(r) < 5 * 1.4826 * np.nanmedian(np.abs(r)))
        fr = lcs[ref][ok]
        F = Fitter(t[sl][ok], fr, np.full(ok.sum(), np.std(np.diff(fr)) / np.sqrt(2)), ldq[ib])
        A = F.fit()
        F.p.rp = A["rp"]
        s = (1 - F.m.light_curve(F.p)) / A["rp"] ** 2
        X = np.vstack([np.ones_like(s), F.tl_poly, np.exp(-A["r1"] * F.tl_ramp), -s]).T
        fA = fr / np.median(fr)
        rs = {v: lcs[v][ok] / np.median(lcs[v][ok]) - fA for v in variants}
        idx_full = np.flatnonzero(ok)  # positions within the clipped series
        per_bin.append((X, rs, idx_full))
        print("bin", ib, "prepared", flush=True)
    n = sl.sum()
    rng = np.random.default_rng(20261221)
    nblk = int(np.ceil(n / block))
    out = {v: [] for v in variants}

    def slope_of(sel_pos):
        res = {v: np.empty(len(wlo)) for v in variants}
        for ib, (X, rs, idx) in enumerate(per_bin):
            # map resampled clipped-series positions to this bin's good rows
            pos = np.searchsorted(idx, sel_pos)
            keep = (pos < len(idx))
            keep[keep] &= idx[pos[keep]] == sel_pos[keep]
            rows = pos[keep]
            Xb = X[rows]
            for v in variants:
                coef, *_ = np.linalg.lstsq(Xb, rs[v][rows], rcond=None)
                res[v][ib] = coef[3] * 1e6
        return {v: np.polyfit(x, res[v], 1, w=1 / sig)[0] for v in variants}, res

    point, point_bins = slope_of(np.arange(n))
    for b in range(nboot):
        starts = rng.integers(0, n - block + 1, nblk)
        sel = (starts[:, None] + np.arange(block)[None, :]).ravel()[:n]
        sl_b, _ = slope_of(np.sort(sel))
        for v in variants:
            out[v].append(sl_b[v])
        if (b + 1) % 100 == 0:
            print("replicate", b + 1, {v: round(float(np.std(out[v])), 2) for v in variants}, flush=True)
    rows = []
    for v in variants:
        a = np.array(out[v])
        rows.append({"ref": ref, "variant": v, "point_slope": point[v], "boot_std": a.std(ddof=1),
                     "p16": np.percentile(a, 16), "p50": np.percentile(a, 50), "p84": np.percentile(a, 84),
                     "nboot": nboot, "block": block})
        pd.DataFrame({"slope": a}).to_csv(f"{OUTD}/bootstrap_{ref}_{v}_b{block}.csv", index=False)
    S = pd.DataFrame(rows)
    print(S.round(2).to_string())
    S.to_csv(f"{OUTD}/bootstrap_summary_{ref}_b{block}.csv", index=False)


if __name__ == "__main__":
    main()
