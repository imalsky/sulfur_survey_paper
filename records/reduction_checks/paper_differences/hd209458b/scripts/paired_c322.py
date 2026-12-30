"""HD 209458b F322W2, item 2 (c): paired depth shifts of Stage 3/4 variants against a control and against the second
Eureka! reduction (Zenodo 22896242, Maguire et al. 2026), all on its 20 bins of 60 nm.

Ours are rebuilt from Stage 4 SpecData as records/reduction_checks/depth_offsets/round2/hd209/second_reduction.py
does (optspec summed over the columns in the bin; masked pixels -> mean of the good ones times n columns), with the
same 5-sigma running-median clip. One recipe for every light curve (recipe A there): our production orbit, the
first 587 integrations (F322W2 production manual_clip) dropped, our MPS-ATLAS quadratic coefficients interpolated to the bin centres and held,
c0 + c1 t, least squares.

Statistic: weighted mean over bins of (depth_variant - depth_reference), weights 1/e_control^2 (fixed), for all 20
bins and for the 17 bins inside 4.0-5.0 um. Error: moving-block bootstrap of integrations (block BLOCK, NBOOT
draws, seed 1), the same resampled integrations in every channel and every light-curve set, every set refitted.

env SPEC=std uses the box spectra (stdspec, sqrt(stdvar)) instead of the optimal ones.
usage: paired_c.py NBOOT BLOCK OUTCSV LABEL=SPECDATA [LABEL=SPECDATA ...]   (the first LABEL is the control)
"""
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
ZU = f"{P}/records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload"
CLIP0 = 587


def clip5(f):
    m = median_filter(f, size=21, mode="nearest")
    r = f - m
    s = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
    return np.abs(r) > 5 * s


def theirs():
    with h5py.File(f"{ZU}/light curves/HD209_f332w2_Eureka_spectroscopic_light_curves.h5") as h:
        t = h["time"][()].astype(float)
        f, e = h["flux"][()].astype(float), h["err"][()].astype(float)  # F322W2 file names the flux "flux"
        m = np.logical_not(h["nan_mask"][()].astype(bool))
        lo, hi = h["wave_low"][()], h["wave_hi"][()]
    m = m | ~np.isfinite(f) | np.array([clip5(np.where(np.isfinite(x), x, np.nanmedian(x))) for x in f])
    return t, f, e, m, lo, hi


def ours(spec, lo, hi):
    with h5py.File(spec) as h:
        t = h["time"][()].astype(float)
        k = __import__("os").environ.get("SPEC", "opt")
        sp, sm, w = h[f"{k}spec"][()].astype(float), h["optmask"][()] != 0, h["wave_1d"][()]
        se = h["opterr"][()].astype(float) if k == "opt" else np.sqrt(h["stdvar"][()].astype(float))
    sp[sm] = np.nan
    of, oe = [], []
    for a, b in zip(lo, hi):
        c = (w >= a) & (w < b)
        x, ex = sp[:, c], se[:, c]
        n = c.sum()
        of.append(np.nanmean(x, axis=1) * n)
        oe.append(np.sqrt(np.nansum(np.where(np.isfinite(x), ex**2, 0), axis=1)) * n / np.maximum(1, np.isfinite(x).sum(1)))
    of, oe = np.array(of), np.array(oe)
    om = ~np.isfinite(of) | np.array([clip5(f) for f in of])
    return t, of, oe, om


def fit_set(lc, idx, orbit, u):
    t, f, e, m = lc
    out = [L.fit_channel(t[idx], f[k][idx], e[k][idx], m[k][idx], orbit, u[k]) for k in range(f.shape[0])]
    return np.array([o[0] for o in out]) * 1e6, np.array([o[1] for o in out]) * 1e6


def main():
    nboot, block, outcsv = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    sets = [a.split("=", 1) for a in sys.argv[4:]]
    v = L.our_visit("HD209458b_F322W2", "nrcalong")
    tt, tf, te, tm, lo, hi = theirs()
    mid = 0.5 * (lo + hi)
    u = np.column_stack([np.interp(mid, v["wave"], v["ld"][:, k]) for k in (0, 1)])
    lcs = {lab: ours(p, lo, hi) for lab, p in sets}
    lcs["theirs"] = (tt, tf, te, tm)
    for lab, lc in lcs.items():
        if np.nanmax(np.abs(lc[0] - tt)) * 86400 > 1:
            raise ValueError(f"{lab}: times differ")
    keep = np.arange(CLIP0, tt.size)
    labs = list(lcs)
    ctrl = labs[0]
    full = {lab: fit_set(lcs[lab], keep, v["orbit"], u) for lab in labs}
    w = 1 / full[ctrl][1] ** 2
    sel = mid < 3.9  # F322W2: the second statistic is the bins below 3.9 um (the F444W 4.0-5.0 um cut does not apply)

    def stat(d, ref):
        dd = d - ref
        return np.sum(w * dd) / np.sum(w), np.sum(w[sel] * dd[sel]) / np.sum(w[sel])

    rng = np.random.default_rng(1)
    n = keep.size
    nb = int(np.ceil(n / block))
    boots = {lab: [] for lab in labs}
    for b in range(nboot):
        starts = rng.integers(0, n - block + 1, nb)
        idx = keep[np.concatenate([np.arange(s, s + block) for s in starts])[:n]]
        idx.sort()
        for lab in labs:
            boots[lab].append(fit_set(lcs[lab], idx, v["orbit"], u)[0])
        print(f"boot {b + 1}/{nboot}", flush=True)
    boots = {lab: np.array(x) for lab, x in boots.items()}
    rows = []
    for lab in labs:
        for refname in (ctrl, "theirs"):
            if lab == refname:
                continue
            s20, s17 = stat(full[lab][0], full[refname][0])
            bs = np.array([stat(boots[lab][i], boots[refname][i]) for i in range(nboot)]) if nboot else np.full((1, 2), np.nan)
            rows.append(dict(label=lab, minus=refname, shift20_ppm=s20, err20_ppm=np.std(bs[:, 0], ddof=1) if nboot > 1 else np.nan,
                             shift17_ppm=s17, err17_ppm=np.std(bs[:, 1], ddof=1) if nboot > 1 else np.nan,
                             median_err_ratio_vs_ctrl=np.median(full[lab][1] / full[ctrl][1])))
            print(f"{lab:10s} minus {refname:8s}: 20 bins {s20:+7.2f} +- {rows[-1]['err20_ppm']:.2f} ppm; "
                  f"4.0-5.0 um {s17:+7.2f} +- {rows[-1]['err17_ppm']:.2f}; err ratio vs ctrl {rows[-1]['median_err_ratio_vs_ctrl']:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(outcsv, index=False)
    per = pd.DataFrame({"wave": mid, **{f"d_{lab}": full[lab][0] for lab in labs}, **{f"e_{lab}": full[lab][1] for lab in labs}})
    per.to_csv(outcsv.replace(".csv", "_perbin.csv"), index=False)


if __name__ == "__main__":
    main()
