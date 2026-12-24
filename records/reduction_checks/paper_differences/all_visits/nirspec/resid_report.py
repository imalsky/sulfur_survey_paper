"""Per-bin residuals of every NIRSpec detector (pass-bar form, current products): offset, slope, error ratio, structure."""
import json, sys
import numpy as np, pandas as pd
import lib as L
C, R = L.C, L.R
import least_squares_fit as LS
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
rows = []
for target, det in [a.split(":") for a in sys.argv[1:]]:
    s = R.load_settings(target, det)
    topdir = R.topdir_of(target)
    orb = json.loads((topdir / "orbit.json").read_text())
    fits = LS.fit_channels(s, topdir, "pub", orb)
    g = C.group_bar(fits, det, s["pub_file"], s["fit_band_um"])
    wave, d_pub, e_pub, d_ours, e_ours, resid = g["_plot"]
    diff = (d_ours - d_pub) * 1e6
    sig = np.hypot(e_ours, e_pub) * 1e6
    # runs of same-sign residual beyond 1 sigma
    runs, cur = [], []
    for i, r in enumerate(resid):
        if abs(r) > 1 and (not cur or np.sign(resid[cur[-1]]) == np.sign(r) and i == cur[-1] + 1):
            cur.append(i)
        else:
            if len(cur) >= 3: runs.append(cur)
            cur = [i] if abs(r) > 1 else []
    if len(cur) >= 3: runs.append(cur)
    big = [(round(float(wave[i]), 3), round(float(resid[i]), 2), round(float(diff[i] + g["offset_ppm"]), 0)) for i in np.argsort(-np.abs(resid))[:4]]
    ratio = e_ours / e_pub
    # error ratio trend with wavelength
    sl = np.polyfit(wave - wave.mean(), ratio, 1)[0]
    half = len(wave) // 2
    print(f"{target} {det}: n{len(wave)} off {g['offset_ppm']:+.1f} slope {g['slope_ppm_per_um']:+.1f}+-{g['slope_err_scaled_ppm_per_um']:.1f} ({g['slope_over_scaled_err']:.1f}) med|r| {g['median_abs_resid_sigma']:.2f} >2: {g['fraction_beyond_2sigma']:.2f} ratio med {g['median_error_ratio_ours_over_published']:.2f} (blue half {np.median(ratio[:half]):.2f} red half {np.median(ratio[half:]):.2f}, range {ratio.min():.2f}-{ratio.max():.2f}) chi2/dof line {g['chi2_per_dof_about_line']:.2f}")
    print("   largest |resid| (wave, sigma, ppm diff incl offset):", big, "| runs>=3 beyond 1sigma:", [(round(float(wave[r[0]]),3), round(float(wave[r[-1]]),3), round(float(np.mean(resid[r])),2)) for r in runs])
    print("   not compared published bins:", g["published_bins_not_compared_um"])
    pd.DataFrame(dict(wave=wave, ours_minus_pub_ppm=diff, resid_sigma=resid, err_ratio=ratio, d_pub=d_pub*1e6, e_pub=e_pub*1e6, e_ours=e_ours*1e6)).to_csv(f"{P}records/reduction_checks/paper_differences/all_visits/nirspec/resid_{target}_{det}.csv", index=False)
