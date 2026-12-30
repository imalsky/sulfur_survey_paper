import json, numpy as np, pandas as pd
import lib as L
C, R = L.C, L.R
import least_squares_fit as LS
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
def load(n):
    rows = [l.split() for l in open(P + f"records/published_spectra/raw/HAT-P-12b/HAT_P_12_b_3.10993_5841_{n}.tbl") if l.strip() and l[0] not in "\\|"]
    w = np.array([float(r[0]) for r in rows]); d = np.array([float(r[2]) for r in rows]) / 100; e = np.array([float(r[3]) for r in rows]) / 100
    rp = np.sqrt(d); er = e / (2 * rp)
    return pd.DataFrame({"wave": w, "wave_low": w - .01, "wave_hig": w + .01, "rp/rs": rp, "rp/rs_err_low": er, "rp/rs_err_hih": er})
s = R.load_settings("HAT-P-12b", "nrs1"); topdir = R.topdir_of("HAT-P-12b")
orb = json.loads((topdir / "orbit.json").read_text()); fits = LS.fit_channels(s, topdir, "pub", orb)
casc = pd.read_csv(s["pub_file"])
for n, name in ((1, "TEATRO (Archive Table B.1)"), (2, "CASCADe (Archive; is the pass-bar ref)")):
    ref = load(n); out = P + f"records/reduction_checks/paper_differences/all_visits/nirspec/h12_ref{n}.csv"; ref.to_csv(out)
    g = C.group_bar(fits, "nrs1", out, s["fit_band_um"])
    print(f"ours vs {name}: n{g['n_bins']} offset {g['offset_ppm']:+.1f} slope {g['slope_ppm_per_um']:+.1f} ({g['slope_over_scaled_err']:.1f}) med|r| {g['median_abs_resid_sigma']:.2f} >2 {g['fraction_beyond_2sigma']:.2f} ratio {g['median_error_ratio_ours_over_published']:.2f}")
    if n == 1: t = ref
# CASCADe (ref as 'ours') against TEATRO
cf = casc.assign(scatter_mult=1.0, rp=casc["rp/rs"], err_lo=casc["rp/rs_err_low"], err_hi=casc["rp/rs_err_hih"])[["wave_low", "wave_hig", "rp", "err_lo", "err_hi", "scatter_mult"]]
g = C.group_bar(cf, "nrs1", P + "records/reduction_checks/paper_differences/all_visits/nirspec/h12_ref1.csv", s["fit_band_um"])
print(f"CASCADe vs TEATRO: n{g['n_bins']} offset {g['offset_ppm']:+.1f} slope {g['slope_ppm_per_um']:+.1f} ({g['slope_over_scaled_err']:.1f}) med|r| {g['median_abs_resid_sigma']:.2f} ratio(CASCADe/TEATRO errors) {g['median_error_ratio_ours_over_published']:.2f}")
v = L.our_visit("HAT-P-12b", "nrs1")
a = (v["time"], v["flux"], v["err"], v["mask"]); kw = dict(steps=v["steps"], ramp=False)
ref = load(1)
# pass-bar form needs our bins matched: use group_bar's plot arrays via our fits at different orbits
import numpy as np
def off_vs(ref_df, orbit):
    d = L.fit_all(*a, orbit, v["ld"], **kw)[0]
    f2 = fits.copy(); f2["rp"] = np.sqrt(d)  # same bin order as v (in-band); fits holds all bins
    keep = R.in_fit_band(s["fit_band_um"], fits["wave_low"].to_numpy(), fits["wave_hig"].to_numpy())
    f2.loc[keep, "rp"] = np.sqrt(d)
    g = C.group_bar(f2, "nrs1", P + "records/reduction_checks/paper_differences/all_visits/nirspec/h12_ref1.csv", s["fit_band_um"])
    return g["offset_ppm"], g["slope_ppm_per_um"], g["slope_over_scaled_err"]
print("TEATRO orbit a 11.93 i 89.62:", off_vs(ref, dict(v["orbit"], a=11.93, inc=89.62)))
print("our orbit:", off_vs(ref, v["orbit"]))
print("CASCADe orbit a 11.72 i 88.9 vs TEATRO ref:", off_vs(ref, dict(v["orbit"], a=11.72, inc=88.9)))
