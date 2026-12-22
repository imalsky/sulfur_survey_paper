"""Fit the per-arm light curves of HD 189733b F444W on Zhang et al.'s 21 bins and measure paired depth changes.

usage: fit_arms.py OUTDIR
Reads OUTDIR/seg*.npz (process_seg.py). Bins columns by the production Stage 3 wavelength map into the
production Stage 4 pub bins, fits each arm with the record's least-squares model (fitlib.Fitter: fixed orbit,
production quadratic LD, linear trend times exponential ramp, 660-integration clip), and for each arm X the
paired change against arm A_eu (our production recipe) from the difference light curve
  r(t) = f_X/med - f_A/med = c0 + c1 tau + c2 exp(-r1_A tau) - Delta * s(t),  s = (1 - T_A(t)) / depth_A,
whose least-squares Delta (ppm) has its error from the residual scatter (times a time-averaging beta).
Writes OUTDIR/fit_bins.csv and OUTDIR/fit_summary.csv.
"""

import glob
import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f444w_slope")
from fitlib import CLIP, TIME_OFFSET, Fitter, bar_slope, fixed_slope, lcfile  # noqa: E402

TOP = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HD189733b_F444W"
BASE = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f444w_slope/"
        "logs/s1_baseline.csv")


def beta(res, ns=(10, 30, 100, 300)):
    """Time-averaging red-noise factor: max over bin sizes of measured/expected binned rms."""
    s1 = np.std(res)
    b = []
    for n in ns:
        m = len(res) // n
        if m < 5:
            continue
        rb = res[: m * n].reshape(m, n).mean(1)
        b.append(np.std(rb) / (s1 / np.sqrt(n) * np.sqrt(m / (m - 1))))
    return max(1.0, max(b))


def main():
    out = sys.argv[1]
    files = sorted(glob.glob(f"{out}/seg*.npz"))
    segs = [np.load(f) for f in files]
    keys = [k for k in segs[0].files if k[:2] in ("A_", "A0", "B1", "B2")]
    t = np.concatenate([s["time"] for s in segs]) - TIME_OFFSET
    spec = {k: np.concatenate([s[k] for s in segs], axis=0) for k in keys}
    print("segments", [f.rsplit("/", 1)[1] for f in files], "integrations", len(t))
    with h5py.File(glob.glob(f"{TOP}/nrcalong/Stage3/S3_*/ap5_bg15/*SpecData.h5")[0], "r") as h:
        wave = h["wave_1d"][:]
        xcols = h["x"][:]
        tprod = h["time"][:] - TIME_OFFSET
    import xarray as xr

    d = xr.open_dataset(lcfile("pub"))
    wlo, whi, ldq = d.wave_low.values, d.wave_hi.values, d["exotic-ld_quad"].values
    d.close()
    assert xcols[0] == 738 and len(xcols) == spec[keys[0]].shape[1]
    # integrations on disk vs production (a partial run uses the matching subset)
    full = len(segs) == 11
    if full:
        assert len(t) == len(tprod) and np.allclose(t, tprod, atol=2e-6), "time axis differs from production"
    sl = t > tprod[CLIP] - 1e-7  # the 660-integration clip, by time
    base = pd.read_csv(BASE)
    rows = []
    # columns with a static-flagged pixel in the box are NaN in some segment (box() leaves them NaN): drop them
    # from every segment and arm, so every light curve sums the same columns
    nancol = np.zeros(len(wave), bool)
    for k in keys:
        nancol |= np.isnan(spec[k]).any(axis=0)
    print("columns dropped (static flags in the box):", int(nancol.sum()), "of", len(wave))
    for ib in range(len(wlo)):
        cols = (wave >= wlo[ib]) & (wave < whi[ib]) & np.logical_not(nancol)
        lcs = {k: np.nansum(spec[k][:, cols], axis=1) for k in keys}
        tt = t[sl]
        ok = np.ones(sl.sum(), bool)
        for k in keys:
            f = lcs[k][sl]
            med = pd.Series(f).rolling(31, center=True, min_periods=5).median().to_numpy()
            r = f / med - 1
            ok &= np.isfinite(r) & (np.abs(r) < 5 * 1.4826 * np.nanmedian(np.abs(r)))
        res = {}
        for k in keys:
            f = lcs[k][sl][ok]
            F = Fitter(tt[ok], f, np.full(ok.sum(), np.std(np.diff(f)) / np.sqrt(2)), ldq[ib])
            v = F.fit()
            v["F"] = F
            res[k] = v
        A = res["A_eu"]
        FA = A["F"]
        FA.p.rp = A["rp"]
        TA = FA.m.light_curve(FA.p)
        depA = A["rp"] ** 2
        s = (1 - TA) / depA
        tau = FA.tl_ramp
        fA = lcs["A_eu"][sl][ok]
        fA = fA / np.median(fA)
        row = {"bin": ib, "wave": 0.5 * (wlo[ib] + whi[ib]), "ncols": int(cols.sum()), "npts": int(ok.sum())}
        for k in keys:
            row[f"depth_{k}"] = res[k]["rp"] ** 2 * 1e6
            row[f"depth_err_{k}"] = 2 * res[k]["rp"] * res[k]["rp_err"] * 1e6
            fX = lcs[k][sl][ok]
            fX = fX / np.median(fX)
            r = fX - fA
            X = np.vstack([np.ones_like(tau), FA.tl_poly, np.exp(-A["r1"] * tau), -s]).T
            coef, *_ = np.linalg.lstsq(X, r, rcond=None)
            resid = r - X @ coef
            cov = np.linalg.inv(X.T @ X) * np.var(resid, ddof=4)
            b = beta(resid)
            row[f"dpair_{k}"] = coef[3] * 1e6
            row[f"dpair_err_{k}"] = np.sqrt(cov[3, 3]) * b * 1e6
            row[f"beta_{k}"] = b
            row[f"scat_{k}"] = np.std(np.diff(fX)) / np.sqrt(2) * 1e6
        rows.append(row)
        print(ib, round(row["wave"], 3), {k: round(row[f"dpair_{k}"], 1) for k in keys}, flush=True)
    tab = pd.DataFrame(rows)
    tab["d_pub"] = base.d_pub.values
    tab["e_pub"] = base.e_pub.values
    tab["d_prod"] = base.d_emcee.values
    tab["e_prod"] = base.e_emcee.values
    tab.to_csv(f"{out}/fit_bins.csv", index=False)
    w = tab.wave.values
    sig = np.hypot(tab.e_prod.values, tab.e_pub.values)
    prod = bar_slope(w, tab.d_prod.values, tab.e_prod.values, tab.d_pub.values, tab.e_pub.values)
    summ = [{"arm": "production (emcee)", "slope_vs_zhang": prod["slope"], "scaled_err": prod["slope_err_scaled"],
             "n_sigma": prod["n_sigma"], "med_abs": prod["med_abs"]}]
    for k in keys:
        # own-arm fit against Zhang (production errors), and production plus the paired change
        own = bar_slope(w, tab[f"depth_{k}"].values, tab.e_prod.values, tab.d_pub.values, tab.e_pub.values)
        dp = tab[f"dpair_{k}"].values
        de = tab[f"dpair_err_{k}"].values
        x = w - w.mean()
        if k != "A_eu":
            co, cv = np.polyfit(x, dp, 1, w=1 / de, cov="unscaled")
            chi = np.sum(((dp - np.polyval(co, x)) / de) ** 2) / (len(x) - 2)
            pslope, perr = co[0], np.sqrt(cv[0, 0] * max(1.0, chi))
        else:
            pslope, perr, chi = 0.0, 0.0, np.nan
        withp = bar_slope(w, tab.d_prod.values + dp, tab.e_prod.values, tab.d_pub.values, tab.e_pub.values)
        summ.append({"arm": k, "slope_vs_zhang": own["slope"], "scaled_err": own["slope_err_scaled"],
                     "n_sigma": own["n_sigma"], "med_abs": own["med_abs"],
                     "paired_slope_vs_A_eu": pslope, "paired_slope_err": perr, "paired_chi2dof": chi,
                     "paired_offset_mean_ppm": float(np.average(dp, weights=1 / np.maximum(de, 1e-9) ** 2)),
                     "prod_plus_paired_slope_vs_zhang": withp["slope"],
                     "prod_plus_paired_n_sigma": withp["n_sigma"],
                     "fixed_weight_slope_of_paired": fixed_slope(w, dp, sig)})
    S = pd.DataFrame(summ)
    S.to_csv(f"{out}/fit_summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(S.round(2).to_string())


if __name__ == "__main__":
    main()
