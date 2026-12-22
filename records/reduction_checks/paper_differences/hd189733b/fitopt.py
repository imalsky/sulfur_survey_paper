"""Background differences applied to the production light curves through the optimal-extraction weights, refitted.

usage: fitopt.py FILTER [NBOOT] [NWORK]       (FILTER F322W2 or F444W; reads outopt322/ or outopt444/opt_seg*.npz)

For each variant X (process_opt.py), LC_X(bin, t) = LC_prod(bin, t) + r_bin * sum over the bin's columns of
delta_X(t, column), r_bin the production ratio of the Stage 4 light curve to the column sum of optspec. Both arms
(production and X) are fitted in full with the production model and identical masks (Stage 4 mask, start trim, F322W2
spot window); Delta = depth_X - depth_prod. The paired regression (fit322.py) gives the same Delta with less noise
and is bootstrapped in moving blocks of 20 integrations, the same blocks in every bin.
The 6-row box spectra (s6_eu: our background; s6_fu: Fu et al. 2024 A background) are fitted as independent arms.
Statistics with the pass bar's sigma: slope (fixed weights 1/sigma) and, for F322W2, the step at 3.05 um.
delta and the 6-row spectra are put in the production flux units with a per-column scale (optspec over our box
spectrum of segment 1, same Stage 1), since the rateints are in DN/s.
Writes OUTDIR/fitopt_bins.csv and fitopt_summary.csv.
"""

import glob
import os
import sys
from multiprocessing import get_context

import h5py
import numpy as np
import pandas as pd
import xarray as xr

FILT = sys.argv[1]
NBOOT = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
NWORK = int(sys.argv[3]) if len(sys.argv) > 3 else 6
O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
HC = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks"
if FILT == "F322W2":
    sys.path.insert(0, f"{HC}/f322w2_slope")
    from fitlib322 import SPOT_FU_D, TIME_OFFSET, TOP, TRIM, Fitter, lcfile  # noqa: E402
    OUT, AP, NSEG, H = f"{O}/outopt322", "ap9_bg14", 14, f"{HC}/f322w2_slope"
    BOX1 = f"{O}/out/seg001.npz"
else:
    BOX1 = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1/outbg/seg001.npz"
    sys.path.insert(0, f"{HC}/f444w_slope")
    from fitlib import CLIP as TRIM, TIME_OFFSET, TOP, Fitter, lcfile  # noqa: E402
    SPOT_FU_D = None
    OUT, AP, NSEG, H = f"{O}/outopt444", "ap5_bg15", 11, f"{HC}/f444w_slope"
BREAK = 3.05
DV = ["zh", "sparta", "zh_ni", "sparta_ni", "rowonly", "fu", "raw", "box_sparta_ni", "box_zh_ni", "box_fu", "box_raw"]
PV = DV + ["s6_eu", "s6_fu"]  # paired variants; the 6-row arms are paired against production too


def stats(w, d, sig):
    x = w - w.mean()
    slope = np.polyfit(x, d, 1, w=1 / sig)[0]
    if FILT != "F322W2":
        return slope, np.nan
    hi = w >= BREAK
    wt = 1 / sig**2
    return slope, np.average(d[hi], weights=wt[hi]) - np.average(d[~hi], weights=wt[~hi])


def fit_one(a):
    t, f, u = a
    F = Fitter(t, f, np.full(len(f), np.std(np.diff(f)) / np.sqrt(2)), u)
    v = F.fit()
    return v["rp"] ** 2 * 1e6


def main():
    files = sorted(glob.glob(f"{OUT}/opt_seg*.npz"))
    assert len(files) == NSEG, f"need {NSEG} segments, found {len(files)}"
    z = [np.load(f) for f in files]
    t = np.concatenate([s["time"] for s in z]) - TIME_OFFSET
    delta = {}
    for k in DV:
        key = "d" + ("box_" + k[4:] if k.startswith("box_") else "opt_" + k)
        delta[k] = np.concatenate([s[key] for s in z], axis=0).astype(np.float64)
    s6 = {k: np.concatenate([s[f"s6_{k}"] for s in z], axis=0) for k in ("eu", "fu")}
    with h5py.File(glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/{AP}/*SpecData.h5")[0], "r") as h:
        wave = h["wave_1d"][:]
        tprod = h["time"][:] - TIME_OFFSET
        optspec = h["optspec"][:]
    assert np.allclose(t, tprod, atol=2e-6), "time axis differs from production"
    # delta is in the rateints units (DN/s); production optspec is in electrons per integration after the flat.
    # Per-column scale g = median over segment 1 of optspec / our box spectrum (same S1, eu background).
    eu_box = np.load(BOX1)["eu"]
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.nanmedian(optspec[: len(eu_box)] / eu_box, axis=0)
    fin = np.isfinite(g)
    g = np.interp(np.arange(len(g)), np.flatnonzero(fin), g[fin])
    print("unit scale g: median %.4f, 5-95 %% %.4f-%.4f, interpolated columns %d"
          % (np.median(g), *np.percentile(g, [5, 95]), int((~fin).sum())), flush=True)
    for k in delta:
        delta[k] *= g[None, :]
    for k in s6:
        s6[k] = s6[k] * g[None, :]
    d = xr.open_dataset(lcfile("pub"))
    lc, msk = d.data.values.copy(), d.mask.values
    wlo, whi, ldq = d.wave_low.values, d.wave_hi.values, d["exotic-ld_quad"].values
    d.close()
    keep = np.ones(len(t), bool)
    keep[:TRIM] = False
    if SPOT_FU_D is not None:
        keep[SPOT_FU_D[0]:SPOT_FU_D[1]] = False
    base = pd.read_csv(f"{H}/logs/s1_baseline.csv")
    fu = pd.read_csv(f"{H}/logs/s5_fu.csv")
    sig = base.sigma_bar.values
    wmid = 0.5 * (wlo + whi)
    nb = len(wlo)
    arms, rows = {}, []
    for ib in range(nb):
        cols = (wave >= wlo[ib]) & (wave < whi[ib])
        r_b = np.nanmedian(lc[ib] / optspec[:, cols].sum(axis=1))
        ok = keep & ~msk[ib] & np.isfinite(lc[ib])
        nanc = {k: int(np.isnan(delta[k][:, cols]).all(axis=0).sum()) for k in DV}
        a = {"prod": lc[ib]}
        for k in DV:
            a[k] = lc[ib] + r_b * np.nansum(delta[k][:, cols], axis=1)
        for k in ("eu", "fu"):
            a[f"s6_{k}"] = np.nansum(s6[k][:, cols], axis=1)
        for k in a:
            ok &= np.isfinite(a[k])
        arms[ib] = (ok, a)
        rows.append({"bin": ib, "wave": wmid[ib], "ncols": int(cols.sum()), "r_b": r_b, "nkept": int(ok.sum()),
                     "nan_cols_max": max(nanc.values()),
                     "mean_rel_delta_sparta": float(np.nanmean(r_b * np.nansum(delta["sparta"][:, cols], 1) / lc[ib]))})
    # full fits of every arm, identical masks
    names = ["prod"] + DV + ["s6_eu", "s6_fu"]
    jobs = [(t[arms[ib][0]], arms[ib][1][k][arms[ib][0]], ldq[ib]) for ib in range(nb) for k in names]
    with get_context("fork").Pool(NWORK) as pool:
        dep = np.array(pool.map(fit_one, jobs)).reshape(nb, len(names))
    full = {k: dep[:, j] for j, k in enumerate(names)}
    tab = pd.DataFrame(rows)
    for k in names:
        tab[f"depth_{k}"] = full[k]
    # paired regression and bootstrap
    per_bin = []
    for ib in range(nb):
        ok, a = arms[ib]
        tt = t[ok]
        fr = a["prod"][ok]
        F = Fitter(tt, fr, np.full(ok.sum(), np.std(np.diff(fr)) / np.sqrt(2)), ldq[ib])
        A = F.fit()
        F.p.rp = A["rp"]
        s = (1 - F.m.light_curve(F.p)) / A["rp"] ** 2
        X = np.vstack([np.ones_like(s), F.tl_poly, np.exp(-A["r1"] * F.tl_ramp), -s]).T
        fA = fr / np.median(fr)
        rs = {k: a[k][ok] / np.median(a[k][ok]) - fA for k in PV}
        per_bin.append((X, rs, np.flatnonzero(ok[keep])))
        for k in PV:
            coef, *_ = np.linalg.lstsq(X, rs[k], rcond=None)
            tab.loc[ib, f"pair_{k}"] = coef[3] * 1e6
    n = keep.sum()
    rng = np.random.default_rng(20261223)
    nblk = int(np.ceil(n / 20))
    boot = {k: np.empty((NBOOT, nb)) for k in PV}
    for b in range(NBOOT):
        st = rng.integers(0, n - 20 + 1, nblk)
        sel = np.sort((st[:, None] + np.arange(20)[None, :]).ravel()[:n])
        for ib, (X, rs, idx) in enumerate(per_bin):
            pos = np.searchsorted(idx, sel)
            kk = pos < len(idx)
            kk[kk] &= idx[pos[kk]] == sel[kk]
            Xb = X[pos[kk]]
            M = np.linalg.inv(Xb.T @ Xb) @ Xb.T
            for k in PV:
                boot[k][b, ib] = (M @ rs[k][pos[kk]])[3] * 1e6
    tab["sigma_bar"] = sig
    tab.to_csv(f"{OUT}/fitopt_bins.csv", index=False)
    summ = []
    if FILT == "F322W2":
        refs = {"ours-Zhang": base.d_emcee.values - base.d_pub.values,
                "Fu-Zhang": fu.d_fu_rebinned.values - fu.d_zhang.values,
                "ours-Fu": base.d_emcee.values - fu.d_fu_rebinned.values}
    else:
        refs = {"ours-Zhang": base.d_emcee.values - base.d_pub.values,
                "Fu-Zhang": fu.d_fu_rebinned.values - fu.d_zhang.values,
                "ours-Fu": base.d_emcee.values - fu.d_fu_rebinned.values}
    for nm, dd in refs.items():
        sl, stp = stats(wmid, dd, sig)
        summ.append({"quantity": f"tabled {nm}", "slope": sl, "slope_std": np.nan, "step": stp, "step_std": np.nan})
    for k in DV:
        sl, stp = stats(wmid, full[k] - full["prod"], sig)
        summ.append({"quantity": f"full-fit {k} - prod", "slope": sl, "slope_std": np.nan, "step": stp,
                     "step_std": np.nan})
        sl, stp = stats(wmid, tab[f"pair_{k}"].values, sig)
        bs = np.array([stats(wmid, x, sig) for x in boot[k]])
        summ.append({"quantity": f"paired {k}", "slope": sl, "slope_std": bs[:, 0].std(ddof=1), "step": stp,
                     "step_std": np.nanstd(bs[:, 1], ddof=1)})
    for k in ("s6_eu", "s6_fu"):
        sl, stp = stats(wmid, tab[f"pair_{k}"].values, sig)
        bs = np.array([stats(wmid, x, sig) for x in boot[k]])
        summ.append({"quantity": f"paired {k} - prod (6-row arm against production)", "slope": sl,
                     "slope_std": bs[:, 0].std(ddof=1), "step": stp, "step_std": np.nanstd(bs[:, 1], ddof=1)})
    bfu = np.array([stats(wmid, x, sig) for x in boot["sparta"] - boot["s6_fu"]])
    sl, stp = stats(wmid, tab["pair_sparta"].values - tab["pair_s6_fu"].values, sig)
    summ.append({"quantity": "paired sparta - s6_fu (predicted Zhang-Fu)", "slope": sl,
                 "slope_std": bfu[:, 0].std(ddof=1), "step": stp, "step_std": np.nanstd(bfu[:, 1], ddof=1)})
    for nm, dd in {"prod - s6_fu (predicted ours-Fu)": full["prod"] - full["s6_fu"],
                   "s6_eu - prod (aperture alone)": full["s6_eu"] - full["prod"],
                   "s6_eu - s6_fu (background at 6 rows)": full["s6_eu"] - full["s6_fu"],
                   "prod+zh - s6_fu (predicted Zhang-Fu)": full["zh"] - full["s6_fu"],
                   "prod+sparta - s6_fu (predicted Zhang-Fu, as coded)": full["sparta"] - full["s6_fu"]}.items():
        sl, stp = stats(wmid, dd, sig)
        summ.append({"quantity": nm, "slope": sl, "slope_std": np.nan, "step": stp, "step_std": np.nan})
    S = pd.DataFrame(summ)
    S.to_csv(f"{OUT}/fitopt_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(tab.round(1).to_string())
    print(S.round(2).to_string())
    # break scan of the predicted ours - Fu (6 rows) and the tabled ours - Fu, as s11_step.py
    if FILT == "F322W2":
        for nm, y in {"pred ours-Fu": full["prod"] - full["s6_fu"], "tabled ours-Fu": refs["ours-Fu"]}.items():
            best = None
            for j in range(2, nb - 1):
                Am = np.c_[np.arange(nb) < j, np.arange(nb) >= j].astype(float) / sig[:, None]
                c, *_ = np.linalg.lstsq(Am, y / sig, rcond=None)
                chi = np.sum((y / sig - Am @ c) ** 2)
                if best is None or chi < best[1]:
                    best = (j, chi, c[1] - c[0])
            print(f"{nm}: best break at {wmid[best[0]] - 0.025:.2f} um, step {best[2]:+.1f} ppm, chi2 {best[1]:.2f}")


if __name__ == "__main__":
    main()
