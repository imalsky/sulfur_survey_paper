"""Background decomposition of HD 189733b F444W: paired depth changes of each background method against ours (eu).

usage: fit_bg.py OUTBGDIR
Variants from process_bg.py: eu, zh, row_eu, col_zh, eu0, plus derived
  sparta = col_zh - rowoff_box: SPARTA remove_bkd_nircam as coded (commits 92bb3c5 to HEAD): the column median of the
           background rows is taken from the data BEFORE the row 1/f median is removed, and both are subtracted, so a
           level common to columns 4-599 and the background rows is subtracted twice
  raw    = no background subtraction
Mechanism check per bin: the out-of-transit and in-transit medians of the extra background a variant subtracts
relative to eu (bgbox_v - bgbox_eu summed over the bin's columns), and the depth change it predicts if it does not
transit, depth * dB / F, against the fitted paired change.
Writes OUTBGDIR/fit_bg_bins.csv, fit_bg_summary.csv.
"""

import glob
import sys

import h5py
import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f444w_slope")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item1")
from fitlib import CLIP, ORBIT, PER, TIME_OFFSET, Fitter, bar_slope, lcfile  # noqa: E402
from fit_arms import BASE, TOP, beta  # noqa: E402


def main():
    out = sys.argv[1]
    files = sorted(glob.glob(f"{out}/seg*.npz"))
    segs = [np.load(f) for f in files]
    t = np.concatenate([s["time"] for s in segs]) - TIME_OFFSET
    cat = {k: np.concatenate([s[k] for s in segs], axis=0) for k in segs[0].files if k != "time"}
    spec = {k: cat[k] for k in ("eu", "zh", "row_eu", "col_zh", "eu0", "raw")}
    spec["sparta"] = cat["col_zh"] - cat["rowoff_box"]
    bgx = {k: spec["raw"] - spec[k] for k in spec}  # background each variant subtracts in the box
    keys = ["eu", "zh", "row_eu", "col_zh", "eu0", "sparta", "raw"]
    print("segments", len(files), "integrations", len(t))
    with h5py.File(glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5")[0], "r") as h:
        wave = h["wave_1d"][:]
        tprod = h["time"][:] - TIME_OFFSET
    d = xr.open_dataset(lcfile("pub"))
    wlo, whi, ldq = d.wave_low.values, d.wave_hi.values, d["exotic-ld_quad"].values
    d.close()
    # a partial run (segments lost to the full disk) must match the start of the production time axis
    assert np.allclose(t, tprod[: len(t)], atol=2e-6), "time axis differs from production"
    sl = t > tprod[CLIP] - 1e-7
    phase = ((t - ORBIT["t0"]) / PER + 0.5) % 1 - 0.5
    intr = np.abs(phase * PER * 24) < 0.5  # central hour of the 1.8 h transit
    oot = np.abs(phase * PER * 24) > 1.2
    nancol = np.zeros(len(wave), bool)
    for k in keys:
        nancol |= np.isnan(spec[k]).any(axis=0)
    print("columns dropped:", int(nancol.sum()))
    base = pd.read_csv(BASE)
    rows = []
    for ib in range(len(wlo)):
        cols = (wave >= wlo[ib]) & (wave < whi[ib]) & np.logical_not(nancol)
        lcs = {k: np.nansum(spec[k][:, cols], axis=1) for k in keys}
        bgs = {k: np.nansum(bgx[k][:, cols], axis=1) for k in keys}
        tt = t[sl]
        ok = np.ones(sl.sum(), bool)
        for k in keys:
            f = lcs[k][sl]
            med = pd.Series(f).rolling(31, center=True, min_periods=5).median().to_numpy()
            r = f / med - 1
            ok &= np.isfinite(r) & (np.abs(r) < 5 * 1.4826 * np.nanmedian(np.abs(r)))
        fr = lcs["eu"][sl][ok]
        F = Fitter(tt[ok], fr, np.full(ok.sum(), np.std(np.diff(fr)) / np.sqrt(2)), ldq[ib])
        A = F.fit()
        F.p.rp = A["rp"]
        TA = F.m.light_curve(F.p)
        depA = A["rp"] ** 2
        s = (1 - TA) / depA
        tau = F.tl_ramp
        fA = fr / np.median(fr)
        row = {"bin": ib, "wave": 0.5 * (wlo[ib] + whi[ib]), "depth_eu": depA * 1e6,
               "F_eu_oot": float(np.median(lcs["eu"][oot]))}
        for k in keys:
            fX = lcs[k][sl][ok]
            fX = fX / np.median(fX)
            r = fX - fA
            X = np.vstack([np.ones_like(tau), F.tl_poly, np.exp(-A["r1"] * tau), -s]).T
            coef, *_ = np.linalg.lstsq(X, r, rcond=None)
            resid = r - X @ coef
            cov = np.linalg.inv(X.T @ X) * np.var(resid, ddof=4)
            row[f"dpair_{k}"] = coef[3] * 1e6
            row[f"dpair_err_{k}"] = np.sqrt(cov[3, 3]) * beta(resid) * 1e6
            dB = bgs[k] - bgs["eu"]  # extra background subtracted by k relative to eu
            row[f"dB_oot_{k}"] = float(np.median(dB[oot]))
            row[f"dB_in_{k}"] = float(np.median(dB[intr]))
            row[f"bg_oot_{k}"] = float(np.median(bgs[k][oot]))
            row[f"bg_intransit_dip_{k}"] = float(1 - np.median(bgs[k][intr]) / np.median(bgs[k][oot]))
            row[f"pred_{k}"] = depA * row[f"dB_oot_{k}"] / row["F_eu_oot"] * 1e6
        rows.append(row)
        print(ib, round(row["wave"], 3), {k: (round(row[f"dpair_{k}"], 1), round(row[f"pred_{k}"], 1)) for k in keys},
              flush=True)
    tab = pd.DataFrame(rows)
    tab["d_pub"], tab["e_pub"] = base.d_pub.values, base.e_pub.values
    tab["d_prod"], tab["e_prod"] = base.d_emcee.values, base.e_emcee.values
    tab.to_csv(f"{out}/fit_bg_bins.csv", index=False)
    w = tab.wave.values
    x = w - w.mean()
    summ = []
    for k in keys:
        dp, de = tab[f"dpair_{k}"].values, tab[f"dpair_err_{k}"].values
        if k == "eu":
            ps = pe = pe_scat = 0.0
            chi = np.nan
        else:
            co, cv = np.polyfit(x, dp, 1, w=1 / de, cov="unscaled")
            chi = np.sum(((dp - np.polyval(co, x)) / de) ** 2) / (len(x) - 2)
            ps, pe, pe_scat = co[0], np.sqrt(cv[0, 0] * max(1.0, chi)), np.sqrt(cv[0, 0] * chi)
        pred = tab[f"pred_{k}"].values
        withp = bar_slope(w, tab.d_prod.values + dp, tab.e_prod.values, tab.d_pub.values, tab.e_pub.values)
        summ.append({"variant": k, "paired_slope_vs_eu": ps, "err_white_bins": pe, "err_from_scatter": pe_scat,
                     "chi2dof": chi, "paired_mean_offset": float(np.mean(dp)),
                     "pred_slope_nontransiting": np.polyfit(x, pred, 1)[0], "pred_mean": float(np.mean(pred)),
                     "corr_pred_vs_paired": float(np.corrcoef(pred, dp)[0, 1]) if k not in ("eu",) else np.nan,
                     "prod_plus_paired_slope_vs_zhang": withp["slope"], "scaled_err": withp["slope_err_scaled"],
                     "n_sigma": withp["n_sigma"], "med_abs": withp["med_abs"]})
    S = pd.DataFrame(summ)
    S.to_csv(f"{out}/fit_bg_summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(S.round(2).to_string())
    print(tab[["wave", "F_eu_oot"] + [f"bg_oot_{k}" for k in keys] + [f"bg_intransit_dip_{k}" for k in keys]].round(4).to_string())


if __name__ == "__main__":
    main()
