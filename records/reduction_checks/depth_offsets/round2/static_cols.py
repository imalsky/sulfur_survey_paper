"""Depth change from the static-flag column mask (our rule: columns with a DO_NOT_USE pixel within 1 row of the trace in
every integration are left out of the Stage 4 bins; a published Eureka! run without the rule keeps them).

Light curves are rebuilt from our Stage 4 pub SpecData (optimal spectra, Stage 3 per-pixel mask applied) on the
pass-bar bin edges, twice: without the masked columns (as production) and with them. Bin flux = mean of good columns
x number of columns. 5-sigma clip against a 21-point running median, then the production model (lib.fit_channel:
our orbit, our coefficients, our steps, ramp and clip). Reports: rebuild-without minus production lsq (fidelity),
and with-minus-without (the rule's effect), pass-bar weighted.
usage: static_cols.py TARGET NPROC
"""
import glob
import multiprocessing
import re
import sys

import h5py
import numpy as np
from scipy.ndimage import median_filter

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"


def clip5(f):
    g = np.where(np.isfinite(f), f, np.nanmedian(f))
    r = g - median_filter(g, size=21, mode="nearest")
    s = 1.4826 * np.median(np.abs(r - np.median(r)))
    return (np.abs(r) > 5 * s) | ~np.isfinite(f)


def job(a):
    return L.fit_channel(*a[:5], a[5], steps=a[6], ramp=a[7], clip=a[8])[:2]


def build(sp, se, w, x, lo, hi, drop):
    f, e = [], []
    for a, b in zip(lo, hi):
        c = (w >= a) & (w < b) & ~np.isin(x, drop)
        n = c.sum()
        xx, ee = sp[:, c], se[:, c]
        ng = np.isfinite(xx).sum(1)
        f.append(np.nanmean(xx, axis=1) * n)
        e.append(np.sqrt(np.nansum(np.where(np.isfinite(xx), ee**2, 0), axis=1)) * n / np.maximum(ng, 1))
    return np.array(f), np.array(e)


def main():
    T, nproc = sys.argv[1], int(sys.argv[2])
    det = "nrcalong"
    v = L.our_visit(T, det)
    ecf = glob.glob(f"{P}/data/inhouse_reductions/{T}/ecf/{det}/s4_pub/*.ecf")[0]
    drop = [int(k) for k in re.findall(r"\d+", L.parse_ecf_key(ecf, "mask_columns"))]
    sf = glob.glob(f"{P}/data/inhouse_reductions/{T}/{det}/Stage4_pub/*/*/*SpecData.h5")[0]
    with h5py.File(sf) as h:
        sp = h["optspec"][()].astype(float)
        se = h["opterr"][()].astype(float)
        m = h["optmask"][()] != 0
        w, x, t = h["wave_1d"][()], h["x"][()], h["time"][()].astype(float)
    if not np.allclose(t, v["time"]):
        raise ValueError("SpecData and LCData times differ")
    sp[m] = np.nan
    lo, hi = v["lo"], v["hi"]
    inb = lambda d: sum(np.sum(np.isin(x[(w >= a) & (w < b)], d)) for a, b in zip(lo, hi))  # noqa: E731
    print(f"{T}: {len(lo)} bins, {len(drop)} masked columns ({inb(drop)} inside the bins); per-pixel masked "
          f"{m.mean()*100:.3f} %")
    kw = (v["steps"], v["ramp"], v["clip"])
    res = {}
    with multiprocessing.Pool(nproc) as pool:
        res["prod"] = np.array(pool.map(job, [(v["time"], v["flux"][k], v["err"][k], v["mask"][k], v["orbit"], v["ld"][k], *kw)
                                              for k in range(len(lo))]))
        for name, d in (("without", drop), ("with", [])):
            f, e = build(sp, se, w, x, lo, hi, d)
            mk = np.array([clip5(ff) for ff in f])
            res[name] = np.array(pool.map(job, [(t, f[k], e[k], mk[k], v["orbit"], v["ld"][k], *kw) for k in range(len(lo))]))
    eo, ep, dp = v["e_ours"], v["e_pub"], v["d_pub"]
    for name in ("prod", "without", "with"):
        o, oe = L.bar_offset(res[name][:, 0], eo, dp, ep)
        print(f"  {name:8s} offset vs published {o:+7.1f} +- {oe:4.1f}")
    for a, b in (("without", "prod"), ("with", "without")):
        dm, de = L.delta(res[a][:, 0], res[b][:, 0], eo, ep)
        dd = (res[a][:, 0] - res[b][:, 0]) * 1e6
        print(f"  {a} minus {b}: {dm:+.1f} +- {de:.1f} ppm (median {np.median(dd):+.1f}, rms {np.sqrt(np.mean(dd**2)):.1f})")
    print(f"  table offset {v['offset_table']:+.1f}")


if __name__ == "__main__":
    main()
