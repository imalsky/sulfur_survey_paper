"""Our current spectra against the BOWIE-ALIGN summary spectra (Zenodo 23244472: Eureka! and Tiberius, R100) of the same visits,
and the published pass-bar reference against each of those. Same estimator as compare.group_bar."""
import json, sys
import numpy as np, pandas as pd
import lib as L
C, R = L.C, L.R
import least_squares_fit as LS
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
Z = P + "records/published_spectra/raw/zenodo_23244472/transmission_spectra/"
def snap(ref, fits):
    lo, hi = fits["wave_low"].to_numpy(), fits["wave_hig"].to_numpy()
    for i, r in ref.iterrows():
        k = np.flatnonzero((lo <= r["wave"]) & (hi >= r["wave"]) & (np.abs((hi - lo) - (r["wave_hig"] - r["wave_low"])) < 1e-3))
        if len(k) == 1: ref.loc[i, ["wave_low", "wave_hig"]] = [lo[k[0]], hi[k[0]]]
    return ref
def ref_df(path):
    a = np.loadtxt(path)
    w, bw, d, e = a.T
    rp = np.sqrt(d); er = e / (2 * rp)
    return pd.DataFrame({"wave": w, "wave_low": w - bw / 2, "wave_hig": w + bw / 2, "rp/rs": rp, "rp/rs_err_low": er, "rp/rs_err_hih": er})
def stats(g, label):
    print(f"  {label:44s} n{g['n_bins']:3d} offset {g['offset_ppm']:+7.1f}  slope {g['slope_ppm_per_um']:+7.1f} ({g['slope_over_scaled_err']:.1f})  med|r| {g['median_abs_resid_sigma']:.2f}  ratio {g['median_error_ratio_ours_over_published']:.2f}")
for arg in sys.argv[1:]:
    target, det = arg.split(":")
    s = R.load_settings(target, det); topdir = R.topdir_of(target)
    orb = json.loads((topdir / "orbit.json").read_text())
    fits = LS.fit_channels(s, topdir, "pub", orb)
    print(f"{target} {det}")
    for pipe in ("Eureka", "Tiberius"):
        ref = snap(ref_df(Z + f"{target}_{pipe}_R100_{det}.txt"), fits)
        f = Z + f"_tmp_{target}_{pipe}_{det}.csv"
        # write to scratch, not into the data folder
        out = P + f"records/reduction_checks/paper_differences/all_visits/nirspec/ref_{target}_{pipe}_{det}.csv"; ref.to_csv(out)
        try:
            g = C.group_bar(fits, det, out, s["fit_band_um"]); stats(g, f"ours vs {pipe} R100 (Zenodo 23244472)")
        except Exception as ex: print("  ours vs", pipe, "failed:", str(ex)[:150])
    # the pass-bar reference as ours-like vs the other pipelines
    pub = pd.read_csv(s["pub_file"])
    pubf = pub.assign(scatter_mult=1.0, rp=pub["rp/rs"], err_lo=pub["rp/rs_err_low"], err_hi=pub["rp/rs_err_hih"])
    for pipe in ("Eureka", "Tiberius"):
        out = P + f"records/reduction_checks/paper_differences/all_visits/nirspec/ref_{target}_{pipe}_{det}.csv"
        try:
            g = C.group_bar(pubf[["wave_low", "wave_hig", "rp", "err_lo", "err_hi", "scatter_mult"]], det, out, s["fit_band_um"]); stats(g, f"pass-bar ref ({s['pub_label'][:22]}) vs {pipe}")
        except Exception as ex: print("  ref vs", pipe, "failed:", str(ex)[:150])
