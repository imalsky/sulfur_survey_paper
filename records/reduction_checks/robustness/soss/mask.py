"""Alternative (6): the published zeroth-order / contaminant column masks, rebuilt from the Stage 3/4 spectra on disk.
usage: mask.py TARGET  -> mask_<target>.pkl {order: {alt: arrays (depth, err, ...) with NaN for unchanged-bin-dropped}}

Light curves are rebuilt as Eureka! 1.4 s4_genLC does (unmasked-column mean, errors in quadrature over the count, then
its 5-sigma box-car clip of each binned series), from the Stage 4 SpecData's own column mask, as the gate; the alternatives
revert the published-mask columns (mask_none) or widen each masked run by 2 columns on both sides (mask_wide2). Only the
bins whose columns change are refitted; the others keep the base refit (change 0).
"""
import glob
import pickle
import re
import sys

import h5py
import numpy as np

import rb

tgt = sys.argv[1]
orders = ["order1"] if tgt.startswith("WASP-166") else ["order1", "order2"]


def spec(path):
    with h5py.File(path) as h:
        sq = lambda a: a.reshape(a.shape[0], a.shape[1])  # noqa: E731  (a trailing length-1 axis in Stage 3 files)
        return dict(flux=sq(h["optspec"][()]), err=sq(h["opterr"][()]), mask=sq(h["optmask"][()]).astype(bool),
                    wave=h["wave_1d"][()], x=h["x"][()])


def rebin(sp, colmask, lo, hi):
    n = len(lo)
    fl = np.full((n, sp["flux"].shape[0]), np.nan)
    er = np.full_like(fl, np.nan)
    for i in range(n):
        idx = np.flatnonzero((sp["wave"] >= lo[i]) & (sp["wave"] < hi[i]))
        m = sp["mask"][:, idx] | colmask[idx][None, :]
        ok = ~m
        cnt = ok.sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            f = np.where(ok, sp["flux"][:, idx], 0.0).sum(1) / cnt
            e = np.sqrt(np.where(ok, sp["err"][:, idx] ** 2, 0.0).sum(1)) / cnt
        f[cnt == 0] = np.nan
        e[cnt == 0] = np.nan
        fl[i], er[i] = f, e
    return fl, er


def s4_clip(row):
    """Eureka!'s 5-sigma box-car clip (clip_binned) of one binned series; clipped points become NaN."""
    from eureka.lib import clipping

    class L:
        def writelog(self, *a, **k):
            pass

    d, m, _ = clipping.clip_outliers(np.array(row), L(), 0.0, "microns", mask=np.zeros(row.size, bool), sigma=5, box_width=5,
                                     maxiters=10, boundary="fill", fill_value="mask", verbose=False)
    out = np.array(d, float)
    out[np.asarray(m, bool)] = np.nan
    return out


res_all = {}
for order in orders:
    v = rb.load(tgt, order)
    top = rb.PROD / tgt / order
    s3 = spec(glob.glob(str(top / "Stage3/S3_*/ap0_bg0/*SpecData.h5"))[0])
    s4p = glob.glob(str(top / "Stage4_sci/S4_*/ap0_bg0/*SpecData.h5"))[0]
    s4 = spec(s4p)
    ecf = glob.glob(str(top / "Stage4_sci/S4_*/ap0_bg0/S4_*.ecf"))[0]
    mc = rb.ecf_key(ecf, "mask_columns")
    pub_cols = np.array([int(c) for c in re.findall(r"\d+", mc)]) if mc and mc != "None" else np.array([], int)
    # production column mask = Stage 4's optmask columns that Stage 3 does not have
    prodcol = s4["mask"].all(0) & ~s3["mask"].all(0)
    pubmask = np.isin(s3["x"], pub_cols)
    n0 = len(v["lo"])
    # gate: rebuild production light curves
    fl, er = rebin(s3, prodcol, v["lo"], v["hi"])
    ok = ~v["mask"] & np.isfinite(fl) & np.isfinite(v["flux"])
    rel = np.abs(fl[ok] / v["flux"][ok] - 1)
    print(f"{tgt} {order}: published-mask columns {pub_cols.size}, production-masked columns {prodcol.sum()}, "
          f"gate rebuilt/LCData flux: max rel diff {rel.max():.2e}, median {np.median(rel):.2e}; err ratio max "
          f"{np.nanmax(np.abs(er[ok] / v['err'][ok] - 1)):.2e}", flush=True)
    alts = {}
    # looser rejection: Stage 4's 5-sigma box-car clip of the binned series switched off (its clipped points are NaN in LCData)
    unclipped = [i for i in range(n0) if np.any(np.isfinite(fl[i]) & np.logical_not(np.isfinite(v["flux"][i])))]
    base = rb.arrays(rb.fit_all(v), n0)
    dep, err = base["depth"].copy(), base["err"].copy()
    if unclipped:
        r = rb.fit_all(v, flux=fl, err=er, chans=unclipped, use_mask=False)
        for i in unclipped:
            dep[i], err[i] = r[i]["depth"], r[i]["err"]
    alts["no_s4_clip"] = dict(depth=dep, err=err, s=base["s"], n=base["n"], u=base["u"], changed=unclipped)
    print(f"  no_s4_clip: {len(unclipped)} bins have clipped points restored ({int(np.sum(np.isfinite(fl) & np.logical_not(np.isfinite(v['flux']))))} points)", flush=True)
    for lab in (("mask_none", "mask_wide2") if pub_cols.size else ()):
        cm = prodcol.copy()
        if lab == "mask_none":
            cm &= ~pubmask
        else:  # widen every masked run by 2 columns each side (in column order)
            order_idx = np.argsort(s3["x"])
            pm = pubmask[order_idx]
            w = pm.copy()
            for sft in (1, 2):
                w[:-sft] |= pm[sft:]
                w[sft:] |= pm[:-sft]
            wm = np.zeros_like(pm)
            wm[order_idx] = w
            cm |= wm
        fl2, er2 = rebin(s3, cm, v["lo"], v["hi"])
        changed = [i for i in range(n0) if not (np.array_equal(np.isfinite(fl2[i]), np.isfinite(fl[i]))
                                                  and np.allclose(np.nan_to_num(fl2[i]), np.nan_to_num(fl[i]), rtol=0, atol=0))]
        print(f"  {lab}: {len(changed)} bins change", flush=True)
        # clip like Stage 4 on changed bins (production clip already in fl via the same function applied below)
        # unchanged bins keep LCData (with Stage 4's own clip); changed bins are rebuilt and clipped the same way
        fnew, enew = v["flux"].copy(), v["err"].copy()
        for i in changed:
            row = fl2[i].copy()
            row[~np.isfinite(row)] = np.nan
            fnew[i] = s4_clip(row)
            enew[i] = er2[i]
        base = rb.arrays(rb.fit_all(v), n0)
        dep, err = base["depth"].copy(), base["err"].copy()
        if changed:
            r = rb.fit_all(v, flux=fnew, err=enew, chans=changed, use_mask=False)
            for i in changed:
                dep[i], err[i] = r[i]["depth"], r[i]["err"]
        for i in range(n0):  # a bin left with no column
            if not np.isfinite(fl2[i]).any():
                dep[i], err[i] = np.nan, np.nan
        out = dict(depth=dep, err=err, s=base["s"], n=base["n"], u=base["u"], changed=changed)
        alts[lab] = out
    res_all[order] = alts
pickle.dump(res_all, open(f"{rb.OUT}/mask_{tgt}.pkl", "wb"))
