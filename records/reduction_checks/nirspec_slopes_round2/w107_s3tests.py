"""WASP-107b G395H (1224/3): tests on our Stage 3 spectra of the NRS2 slope against Sing et al. 2024 (FIREFLy).

1. Box extraction (stdspec) vs optimal (optspec, production), binned here onto the pub grid.
2. Box extraction with our Stage 3 background added back (stdspec + spec_hw-aperture x skylev): the change if
   the published reduction made no Stage 3 background subtraction after its group-level destriping.
3. Region tests on the production least-squares depths (records/.../g395h_slope/logs/case_base_<det>.csv):
   slope with wavelength ranges removed, and the slope of bins that hold a masked column against those that do not.
Every light-curve fit: fitlib.Fitter (our orbit, production Stage 4 LD fixed, c0 + c1, production spot window
clipped), slope against Sing with the production bar errors held (fitlib.bar).

usage: w107_s3tests.py   (writes logs/w107_s3tests.log, logs/w107_s3tests_depths_<det>.csv)
"""

import glob
import re
import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope")
import fitlib as fl  # noqa: E402

OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs"
log = open(f"{OUT}/w107_s3tests.log", "w")


def say(*a):
    print(*a)
    print(*a, file=log, flush=True)


def stats(tag, w, d, e, dp, ep):
    s = fl.bar(w, d, e, dp, ep)
    say(f"  {tag}: slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} ({s['n_sigma']:.2f}), offset {s['offset']:+.1f}, "
        f"med {s['med_abs']:.3f}, n {len(w)}")
    return s


for det in ("nrs1", "nrs2"):
    say(f"== {det} ==")
    prod = fl.production(det)
    dp, ep = fl.reference(det, prod)
    w, e = prod.wave.to_numpy(), prod.e.to_numpy()
    lc = fl.load(det)
    keep = fl.keep_mask(len(lc["t"]))
    s3 = glob.glob(f"{fl.TOP}/{det}/Stage3/S3_*/ap4_bg8/*SpecData.h5")[0]
    h = h5py.File(s3, "r")
    wave = h["wave_1d"][:]
    std, var, opt, oerr = h["stdspec"][:], h["stdvar"][:], h["optspec"][:], h["opterr"][:]
    sky, omask = h["skylev"][:], h["optmask"][:].astype(bool)
    t3 = h["time"][:]
    h.close()
    assert np.allclose(t3, lc["t"]), "Stage 3 and Stage 4 times differ"
    ecf = open(glob.glob(f"{fl.TOP}/ecf/{det}/s4_pub/*.ecf")[0]).read()
    xcols = h5py.File(s3, "r")["x"][:]
    masked = set(int(c) for c in re.findall(r"\d+", re.search(r"^mask_columns\s+\[(.*?)\]", ecf, re.M).group(1)))
    colok = np.array([c not in masked for c in xcols])
    hw = int(re.search(r"^spec_hw\s+(\d+)", open(glob.glob(f"{fl.TOP}/ecf/{det}/s3/*.ecf")[0]).read(), re.M).group(1))
    nap = 2 * hw + 1
    say(f"  Stage 3 {s3.split('/')[-1]}; {len(masked)} masked columns; aperture {nap} rows")

    def binned(spec, sig2, extra_mask=None):
        flux = np.full((len(prod), spec.shape[0]), np.nan)
        err = np.full_like(flux, np.nan)
        hasmask = np.zeros(len(prod), bool)
        for i, (lo, hi) in enumerate(zip(prod.wave_low, prod.wave_hi)):
            sel = (wave >= lo) & (wave < hi)
            hasmask[i] = np.any(sel & ~colok)
            sel &= colok
            good = sel[None, :] & np.isfinite(spec)
            if extra_mask is not None:
                good &= ~extra_mask
            flux[i] = np.where(good, spec, 0).sum(1)
            err[i] = np.sqrt(np.where(good, sig2, 0).sum(1))
        return flux, err, hasmask

    def fit_all(flux, err):
        L = dict(lc)
        L["flux"], L["err"] = flux, err
        orb = fl.OURS[det] | {}
        d = []
        for ch in range(len(prod)):
            v = fl.Fitter(L, ch, lc["ld_quad"][ch], orb, keep).fit()
            d.append(v["rp"] ** 2 * 1e6)
        return np.array(d)

    res = {}
    for tag, spec, sig2, m in (
        ("optimal, binned here", opt, oerr**2, omask),
        ("box (stdspec)", std, var, None),
        ("box + Stage 3 background added back", std + nap * sky, var, None),
    ):
        f, er, hasmask = binned(spec, sig2, m)
        res[tag] = fit_all(f, er)
        stats(tag, w, res[tag], e, dp, ep)
    say(f"  optimal here minus production emcee: rms {np.std(res['optimal, binned here'] - prod.d):.1f} ppm")
    s = fl.bar(w, res["box + Stage 3 background added back"], e, res["box (stdspec)"], 0 * e)
    say(f"  (box+bg) minus box: slope {s['slope']:+.1f} ppm/um, median {np.median(res['box + Stage 3 background added back'] - res['box (stdspec)']):+.1f} ppm")
    bgfrac = np.array([np.nanmedian(nap * sky[:, (wave >= lo) & (wave < hi) & colok].sum(1) /
                                    std[:, (wave >= lo) & (wave < hi) & colok].sum(1))
                       for lo, hi in zip(prod.wave_low, prod.wave_hi)])
    say(f"  aperture background / flux: blue third {np.median(bgfrac[:len(w)//3]):+.2e}, middle {np.median(bgfrac[len(w)//3:2*len(w)//3]):+.2e}, red third {np.median(bgfrac[2*len(w)//3:]):+.2e}")
    pd.DataFrame({"wave": w, "prod": prod.d, "err_prod": e, "sing": dp, "sing_err": ep, "has_masked_col": hasmask,
                  **{k: v for k, v in res.items()}, "bg_over_flux": bgfrac}).to_csv(f"{OUT}/w107_s3tests_depths_{det}.csv", index=False)

    # region tests on the production least-squares depths
    base = pd.read_csv(f"{fl.LOGS}/case_base_{det}.csv").sort_values("ch")
    db = base.d.to_numpy()
    stats("lsq base, all bins", w, db, e, dp, ep)
    lo_, hi_ = w.min(), w.max()
    cuts = [(lo_, hi_ - 0.1), (lo_, hi_ - 0.2), (lo_, hi_ - 0.4), (lo_ + 0.1, hi_), (lo_ + 0.2, hi_), (lo_ + 0.2, hi_ - 0.2)]
    mid = 0.5 * (lo_ + hi_)
    cuts += [(lo_, mid), (mid, hi_)]
    for a, b in cuts:
        k = (w >= a) & (w <= b)
        stats(f"lsq base, {a:.2f}-{b:.2f} um", w[k], db[k], e[k], dp[k], ep[k])
    for flag in (False, True):
        k = hasmask == flag
        if k.sum() > 5:
            stats(f"lsq base, bins {'with' if flag else 'without'} a masked column", w[k], db[k], e[k], dp[k], ep[k])
    # residual after the line, by block of 0.2 um
    s = fl.bar(w, db, e, dp, ep)
    edges = np.arange(np.floor(lo_ * 5) / 5, hi_ + 0.2, 0.2)
    say("  ours minus Sing (offset removed) by 0.2 um block, ppm: " + "; ".join(
        f"{a:.1f}-{a+0.2:.1f} {np.mean(s['diff'][(w>=a)&(w<a+0.2)]):+.0f}+-{np.std(s['diff'][(w>=a)&(w<a+0.2)])/np.sqrt(max(1,((w>=a)&(w<a+0.2)).sum())):.0f}"
        for a in edges[:-1] if ((w >= a) & (w < a + 0.2)).sum() > 0))
